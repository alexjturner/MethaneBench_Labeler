"""
Methane Plume Labeler - FastAPI Backend

Run with:
    uvicorn app:app --host 0.0.0.0 --port 8000

Environment variables:
    IMAGERY_PATH  - path to imagery folder (default: ./imagery)
    DB_PATH       - path to SQLite database file (default: ./labels.db)
    MAX_INVALID_FRAC - skip acquisitions with more than this fraction of
                       invalid (NaN / all-zero) pixels (default: 0.5)
    MAX_CLOUD_FRAC   - skip acquisitions with more than this fraction of
                       cloudy pixels, for files with a cloud_mask (default: 0.5)
    SITE_CACHE_MB    - memory for per-site pixel arrays, read on demand and evicted least-recently-used
                       first (default: 2000)
    INDEX_CACHE      - JSON file caching the per-file scene index, so restarts only rescan new or
                       changed files (default: ./imagery_index_cache.json)
    VERBOSE_LOAD     - 1 to print every indexed file at startup (default: only files with exclusions)
    CALIBRATION_KEY  - answer key for training / test mode (default: <calibration file stem>_key.json
                       next to CALIBRATION_FILE; written by MethaneBench_EDA/data_processing/build_calibration_key.py).
                       Without it calibration scenes are served as before, with no feedback or scoring.
    SCENE_METRICS_FILE - per-scene quality metrics stored with each label (default:
                       ./lists/scene_metrics.csv, from MethaneBench_EDA/data_processing/build_scene_metrics.py)
"""

import csv, io, json, base64, sqlite3, random, os, warnings
from collections import OrderedDict
from pathlib import Path
from datetime import datetime
from typing import Optional, List

import numpy as np
import netCDF4 as nc
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.cm as cm
from matplotlib.colors import LinearSegmentedColormap

# Custom colormaps defined once at import time
#_NDVI_CMAP  = LinearSegmentedColormap.from_list('ndvi_tg',  ['#c8b89a', '#1a7a1a'])  # tan → forest green
#_NDVI_CMAP  = LinearSegmentedColormap.from_list('ndvi_tg',  ['#1a7a1a', '#e0e0e0'])  # tan → forest green
_NDVI_CMAP  = LinearSegmentedColormap.from_list('ndvi_tg',  ['#e0e0e0', '#1a7a1a'])  # tan → forest green
_CLOUD_CMAP = LinearSegmentedColormap.from_list('cloud_wg', ['#1c1c1e', '#e0e0e0'])  # dark → light grey
from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import FileResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

# ── Config ────────────────────────────────────────────────────────────────────

IMAGERY_PATH       = Path(os.environ.get("IMAGERY_PATH", "imagery"))
DB_PATH            = Path(os.environ.get("DB_PATH", "labels.db"))
CALIBRATION_FILE   = Path(os.environ.get("CALIBRATION_FILE", "lists/calibration.txt"))
CALIBRATION_KEY    = Path(os.environ.get("CALIBRATION_KEY",
                                         str(CALIBRATION_FILE.with_name(CALIBRATION_FILE.stem + "_key.json"))))
MAX_INVALID_FRAC   = float(os.environ.get("MAX_INVALID_FRAC", "0.5"))
MAX_CLOUD_FRAC     = float(os.environ.get("MAX_CLOUD_FRAC", "0.5"))
# Optional list of scenes to serve after calibration (same format as the calibration
# file); without it every loaded acquisition is served, including background dates
SCENES_FILE        = os.environ.get("SCENES_FILE", "")
# Lazy loading: per-site pixel arrays are read on first use and kept in an LRU cache of this
# size; a small per-file index (dates, shape, invalid / cloud fractions) is cached on disk
SITE_CACHE_MB      = float(os.environ.get("SITE_CACHE_MB", "2000"))
INDEX_CACHE        = Path(os.environ.get("INDEX_CACHE", "imagery_index_cache.json"))
INDEX_CACHE_VERSION = 1
VERBOSE_LOAD       = os.environ.get("VERBOSE_LOAD", "0") == "1"   # print every indexed file
# Per-scene quality metrics (MethaneBench_EDA/data_processing/build_scene_metrics.py), stored with each label
SCENE_METRICS_FILE = Path(os.environ.get("SCENE_METRICS_FILE", "lists/scene_metrics.csv"))

# ΔdR (multi-date methane layer): this acquisition's dR minus the per-pixel median
# dR of the site's other cloud-free acquisitions (any year), minus the scene median
DDR_RANGE      = 0.03   # fixed colour range ± (about ±4 ppm column for Sentinel-2)
MIN_CLEAR_BG   = 3      # Methane/ΔdR pixels with fewer clear background dates are left blank
CLOUD_THRESH   = 0.5    # cloud_mask value treated as cloudy
DISPLAY_SCALE      = 4        # upscale factor for display (129x138 → 516x552)

# Landsat 7 excluded due to scan-line striping artifacts
INSTRUMENTS = {
    "landsat_45": "landsat_45",
    "landsat_89": "landsat_89",
    "sentinel2":  "sentinel2",
}

# ── Global data store ─────────────────────────────────────────────────────────

cal_scenes:  list = []    # calibration scenes in order (from CALIBRATION_FILE)
cal_set:     set  = set() # same as a set for O(1) lookup
serve_ids = None            # scene ids from SCENES_FILE, or None to serve every loaded scene
scene_index: list = []    # [(instr, clat, clon, acq_idx), ...]  shuffled w/ seed 42
scene_by_id: dict = {}    # int scene_id → (instr, clat, clon, acq_idx)
scene_to_id: dict = {}    # (instr, clat, clon, acq_idx) → int scene_id
site_meta:   dict = {}    # "instr|clat|clon" → {path, years, months, days, shape, clat, clon, ...}
_site_cache = OrderedDict()   # "instr|clat|clon" → site_meta entry + channels / cloud_mask (LRU)
                              # (MethaneBench_EDA data_processing scripts put their own arrays here and pop them after)
_site_cache_bytes = 0
cal_key:     dict = {}    # calibration scene tuple → answer-key entry (training / test mode)
cal_key_meta: dict = {}   # {"n_train": int, "n_total": int}
invalid_ids: set  = set() # scene_ids never served (too many invalid or cloudy pixels)
scene_metrics: dict = {}  # (instr, file name, acq_idx) → quality metrics (SCENE_METRICS_FILE)


def _dkey(instr: str, clat: float, clon: float) -> str:
    return f"{instr}|{clat}|{clon}"


def _invalid_fraction(channels) -> np.ndarray:
    """Per-acquisition fraction of pixels that are NaN/masked in any band or zero in all bands."""
    ch  = np.ma.filled(np.ma.asarray(channels, dtype=np.float32), np.nan)
    bad = np.isnan(ch).any(axis=-1) | (ch <= 0).all(axis=-1)
    return bad.reshape(bad.shape[0], -1).mean(axis=1)


def _cloud_fraction(cloud_mask) -> np.ndarray:
    """Per-acquisition fraction of valid pixels flagged as cloud (mask: 1 cloud, 0 clear)."""
    cm = np.ma.filled(np.ma.asarray(cloud_mask, dtype=np.float32), np.nan)
    cm = cm.reshape(cm.shape[0], -1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # all-NaN rows
        frac = np.nanmean(cm, axis=1)
    return np.nan_to_num(frac, nan=0.0)   # all-NaN scenes are caught by _invalid_fraction


def _read_arrays(path: Path):
    """(channels, cloud_mask) of one site file. channels: (acq, H, W, 6) float32 with NaN for
    missing pixels; works for float files and packed int16 files (scale_factor + _FillValue are
    applied on read). cloud_mask: optional per-pixel mask (GEE pulls; 0 clear, 1 cloud) or None."""
    with nc.Dataset(path) as ds:
        channels = np.ma.filled(ds.variables["channels"][:].astype(np.float32), np.nan)
        cloud_mask = ds.variables["cloud_mask"][:] if "cloud_mask" in ds.variables else None
    return channels, cloud_mask


def _scan_file(path: Path) -> dict:
    """Small per-site summary kept in memory (and in INDEX_CACHE): dates, position, shape and the
    per-acquisition invalid / cloud fractions used to skip scenes. The pixel arrays are dropped."""
    channels, cloud_mask = _read_arrays(path)
    with nc.Dataset(path) as ds:
        v = ds.variables
        meta = dict(years=[int(x) for x in v["year"][:]], months=[int(x) for x in v["month"][:]],
                    days=[int(x) for x in v["day"][:]], clat=float(v["clat"][0]),
                    clon=float(v["clon"][0]), resolution=float(v["resolution"][0]))
    meta.update(shape=list(channels.shape[:3]), has_cloud_mask=cloud_mask is not None,
                invalid_frac=[float(x) for x in _invalid_fraction(channels)],
                cloud_frac=([float(x) for x in _cloud_fraction(cloud_mask)]
                            if cloud_mask is not None else None))
    return meta


def _file_sig(path: Path) -> list:
    st = path.stat()
    return [st.st_size, st.st_mtime_ns]


def _load_index_cache() -> dict:
    try:
        cache = json.loads(INDEX_CACHE.read_text())
        return cache if cache.get("version") == INDEX_CACHE_VERSION else {}
    except (OSError, ValueError):
        return {}


def _site(dk: str) -> dict:
    """Full data for one site: its metadata plus the pixel arrays, read from disk on first use
    and kept in a least-recently-used cache of at most SITE_CACHE_MB."""
    global _site_cache_bytes
    if dk in _site_cache:
        _site_cache.move_to_end(dk)
        return _site_cache[dk]
    meta = site_meta[dk]
    channels, cloud_mask = _read_arrays(meta["path"])
    d = dict(meta, channels=channels, cloud_mask=cloud_mask, years=np.asarray(meta["years"]),
             months=np.asarray(meta["months"]), days=np.asarray(meta["days"]))
    _site_cache[dk] = d
    _site_cache_bytes += channels.nbytes + (cloud_mask.nbytes if cloud_mask is not None else 0)
    while _site_cache_bytes > SITE_CACHE_MB * 1e6 and len(_site_cache) > 1:
        _, old = _site_cache.popitem(last=False)
        _site_cache_bytes -= old["channels"].nbytes + (
            old["cloud_mask"].nbytes if old["cloud_mask"] is not None else 0)
    return d


def load_all_data():
    # Only a small per-site index is held at startup; pixel arrays are read on demand (_site).
    # The index is cached in INDEX_CACHE (keyed by file path, size and mtime), so a restart
    # only rescans new or changed files.
    # Invalid scenes stay in scene_index so scene_ids (stored in labels.db) are
    # unchanged; they are only excluded from serving.
    invalid_scenes = set()
    cache = _load_index_cache()
    old_files, new_files = cache.get("files", {}), {}
    n_scanned = 0
    for instr_key, folder_name in INSTRUMENTS.items():
        folder = IMAGERY_PATH / folder_name
        if not folder.exists():
            print(f"  [skip] folder not found: {folder}")
            continue
        for nc_file in sorted(folder.glob("*.nc")):
            try:
                key, sig = str(nc_file.resolve()), _file_sig(nc_file)
                meta = old_files.get(key)
                if meta is None or meta.get("sig") != sig:
                    meta = dict(_scan_file(nc_file), sig=sig)
                    n_scanned += 1
                new_files[key] = meta
                clat, clon = meta["clat"], meta["clon"]
                dk = _dkey(instr_key, clat, clon)
                site_meta[dk] = dict(meta, path=nc_file, instrument=instr_key)

                n_acq  = meta["shape"][0]
                bad    = np.asarray(meta["invalid_frac"]) > MAX_INVALID_FRAC
                cloudy = (np.asarray(meta["cloud_frac"]) > MAX_CLOUD_FRAC if meta["cloud_frac"] is not None
                          else np.zeros(n_acq, dtype=bool))
                for i in range(n_acq):
                    scene_index.append((instr_key, clat, clon, i))
                    if bad[i] or cloudy[i]:
                        invalid_scenes.add((instr_key, clat, clon, i))
                notes = [f"{int(n)} {why}" for n, why in (
                    (bad.sum(), f">{MAX_INVALID_FRAC:.0%} invalid pixels"),
                    ((cloudy & ~bad).sum(), f">{MAX_CLOUD_FRAC:.0%} cloud"),
                ) if n]
                if VERBOSE_LOAD or notes:
                    print(f"  Indexed {n_acq:4d} scenes: {nc_file.name}"
                          + (f"  (excluded: {', '.join(notes)})" if notes else ""))
            except Exception as e:
                print(f"  [error] {nc_file.name}: {e}")

    print(f"  Indexed {len(site_meta)} site files ({n_scanned} scanned, "
          f"{len(site_meta) - n_scanned} from {INDEX_CACHE})")
    if n_scanned or set(new_files) != set(old_files):
        # Keep entries for other imagery folders that share this cache file
        try:
            tmp = INDEX_CACHE.with_suffix(".tmp")
            tmp.write_text(json.dumps({"version": INDEX_CACHE_VERSION, "files": {**old_files, **new_files}}))
            tmp.replace(INDEX_CACHE)
        except OSError as e:
            print(f"  [warn] could not write index cache {INDEX_CACHE}: {e}")

    # Deterministic shuffle
    rng = random.Random(42)
    rng.shuffle(scene_index)

    for i, scene in enumerate(scene_index):
        scene_by_id[i] = scene
        scene_to_id[scene] = i
        if scene in invalid_scenes:
            invalid_ids.add(i)

    print(f"  Total scenes: {len(scene_index)}  "
          f"(excluded {len(invalid_ids)} with >{MAX_INVALID_FRAC:.0%} invalid pixels "
          f"or >{MAX_CLOUD_FRAC:.0%} cloud)")
    _load_calibration_scenes()


def _load_scene_metrics():
    """Read SCENE_METRICS_FILE: numbers as floats (blank / nan as None), the rest as text."""
    if not SCENE_METRICS_FILE.exists():
        print(f"  [warn] no scene metrics file {SCENE_METRICS_FILE}: labels are stored without metrics")
        return
    def val(v):
        try:
            f = float(v)
            return f if np.isfinite(f) else None
        except ValueError:
            return v or None
    with open(SCENE_METRICS_FILE, newline="") as f:
        for r in csv.DictReader(f):
            key = (r.pop("instr"), r.pop("file"), int(r.pop("acq")))
            scene_metrics[key] = {k: val(v) for k, v in r.items()}
    print(f"  Scene metrics: {len(scene_metrics)} scenes from {SCENE_METRICS_FILE}")


def _metrics_for(sid: int):
    instr, clat, clon, acq_idx = scene_by_id[sid]
    return scene_metrics.get((instr, site_meta[_dkey(instr, clat, clon)]["path"].name, acq_idx))


def _read_scene_list(path: Path, label: str) -> list:
    """Scenes listed in a calibration-format file, snapped to loaded scene tuples."""
    scenes = []
    with open(path) as f:
        for line in f:
            line = line.split('#')[0].strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 4:
                scenes.append((parts[0], float(parts[1]), float(parts[2]), int(parts[3])))
    # Build a lookup that tolerates float32 rounding: snap each requested
    # (instr, clat, clon, acq_idx) to the nearest loaded scene tuple.
    def _snap(instr, clat, clon, acq_idx):
        if (instr, clat, clon, acq_idx) in scene_to_id:
            return (instr, clat, clon, acq_idx)
        # Fall back to closest lat/lon match for the same instrument & acq_idx
        best, best_dist = None, float("inf")
        for (si, sc_lat, sc_lon, sc_idx) in scene_to_id:
            if si == instr and sc_idx == acq_idx:
                d = (sc_lat - clat) ** 2 + (sc_lon - clon) ** 2
                if d < best_dist:
                    best_dist, best = d, (si, sc_lat, sc_lon, sc_idx)
        return best  # None if no match

    resolved, missing = [], 0
    for s in scenes:
        snapped = _snap(*s)
        if snapped is not None:
            resolved.append(snapped)
            if label == "Calibration":
                print(f"  {label} scene: {snapped}" + ("" if snapped == s else f"  (snapped from {s})"))
        else:
            missing += 1
            print(f"  {label} scene NOT FOUND: {s}")
    print(f"  {label} scenes loaded from file: {len(resolved)}" + (f" ({missing} not found)" if missing else ""))
    return resolved


def _load_calibration_key():
    """Answer key for training / test mode, matched to the loaded calibration scenes."""
    global cal_key, cal_key_meta
    cal_key, cal_key_meta = {}, {}
    if not CALIBRATION_KEY.exists():
        print(f"  No calibration key ({CALIBRATION_KEY}) — calibration without training / test feedback")
        return
    key = json.loads(CALIBRATION_KEY.read_text())
    for e in key["scenes"]:
        cands = [s for s in cal_scenes if s[0] == e["instr"] and s[3] == e["acq_idx"]]
        if cands:
            best = min(cands, key=lambda s: (s[1] - e["clat"]) ** 2 + (s[2] - e["clon"]) ** 2)
            if (best[1] - e["clat"]) ** 2 + (best[2] - e["clon"]) ** 2 < 1e-6:
                cal_key[best] = e
    cal_key_meta = {"n_train": key["n_train"], "n_total": key["n_total"]}
    print(f"  Calibration key: {len(cal_key)} of {key['n_total']} scenes matched "
          f"({key['n_train']} training, {key['n_total'] - key['n_train']} test)")


def _cal_info(e: dict) -> dict:
    n_train, n_total = cal_key_meta["n_train"], cal_key_meta["n_total"]
    training = e["phase"] == "training"
    return {"phase": e["phase"], "index": e["index"], "n_train": n_train, "n_total": n_total,
            "phase_index": e["index"] if training else e["index"] - n_train,
            "phase_total": n_train if training else n_total - n_train}


def _rasterize(polys: list, H: int, W: int) -> np.ndarray:
    """Pixel mask (H, W) of polygons given as [[col, row], ...] in chip pixels."""
    from matplotlib.path import Path as MPath
    pix = np.stack(np.mgrid[:H, :W][::-1], -1).reshape(-1, 2) + 0.5     # (col, row) pixel centres
    mask = np.zeros(H * W, bool)
    for p in polys:
        if len(p) >= 3:
            mask |= MPath(np.asarray(p, dtype=float)).contains_points(pix)
    return mask.reshape(H, W)


def _score_calibration(e: dict, polygons: list, no_plume: bool) -> dict:
    """Plume / no-plume call, and outline overlap (IoU) with the reference where there is one."""
    answer = "no plume" if no_plume else "plume"
    iou = None
    if e["expected"] == "plume" and answer == "plume" and e["outlines"]:
        ref = _rasterize([o["ring"] for o in e["outlines"]], e["height"], e["width"])
        mine = _rasterize(polygons, e["height"], e["width"])
        union = (ref | mine).sum()
        iou = round(float((ref & mine).sum() / union), 3) if union else 0.0
    return {"expected": e["expected"], "answer": answer, "correct": answer == e["expected"], "iou": iou}


def _load_calibration_scenes():
    """Read CALIBRATION_FILE (fall back to first 10 shuffled scenes) and SCENES_FILE."""
    global cal_scenes, cal_set, serve_ids
    if CALIBRATION_FILE.exists():
        cal_scenes = _read_scene_list(CALIBRATION_FILE, "Calibration")
    else:
        cal_scenes = scene_index[:10]
        print(f"  Calibration file not found — using first 10 shuffled scenes")
    cal_set = set(cal_scenes)
    _load_calibration_key()
    serve_ids = ({scene_to_id[s] for s in _read_scene_list(Path(SCENES_FILE), "Labeling")}
                 if SCENES_FILE else None)


# ── Image rendering ───────────────────────────────────────────────────────────

def _pct_stretch(arr: np.ndarray, lo: float = 2, hi: float = 98) -> np.ndarray:
    """Percentile-stretch a 2-D float array to uint8 [0, 255]."""
    valid = arr[~np.isnan(arr)]
    if not len(valid):
        return np.zeros(arr.shape, dtype=np.uint8)
    p_lo, p_hi = np.percentile(valid, lo), np.percentile(valid, hi)
    if p_hi <= p_lo:
        return np.zeros(arr.shape, dtype=np.uint8)
    out = np.nan_to_num(np.clip((arr - p_lo) / (p_hi - p_lo), 0, 1), nan=0.0)
    return (out * 255).astype(np.uint8)


def _colormap(data: np.ndarray, cmap_or_name, vmin: float, vmax: float) -> Image.Image:
    cmap   = cmap_or_name if callable(cmap_or_name) else cm.get_cmap(cmap_or_name)
    normed = np.clip((data - vmin) / max(vmax - vmin, 1e-9), 0, 1)
    normed = np.nan_to_num(normed, nan=0.5)
    rgb    = (cmap(normed)[:, :, :3] * 255).astype(np.uint8)
    return Image.fromarray(rgb)


def _dr_stack(d: dict) -> np.ndarray:
    """dR for every acquisition of a site, NaN where invalid or cloudy."""
    ch = d["channels"]
    s1, s2 = ch[..., 4], ch[..., 5]
    with np.errstate(invalid="ignore", divide="ignore"):
        dr = np.where((s1 + s2) > 0, (s1 - s2) / (s1 + s2), np.nan).astype(np.float32)
    if d.get("cloud_mask") is not None:
        cloudy = np.ma.filled(np.ma.asarray(d["cloud_mask"], dtype=np.float32), 0.0) >= CLOUD_THRESH
        dr[cloudy] = np.nan
    return dr


def _delta_dr(d: dict, i: int) -> np.ndarray:
    """ΔdR for acquisition i: dR minus the per-pixel median of the other clear dates,
    then minus its own scene median (removes illumination/atmosphere offsets)."""
    dr = _dr_stack(d)
    others = np.delete(dr, i, axis=0)
    with warnings.catch_warnings():          # all-NaN (always cloudy) pixels are expected
        warnings.simplefilter("ignore", RuntimeWarning)
        bg = np.nanmedian(others, axis=0)
        diff = dr[i] - bg
        diff[np.isfinite(others).sum(axis=0) < MIN_CLEAR_BG] = np.nan
        if np.isfinite(diff).any():
            diff -= np.nanmedian(diff)
    return diff


def _get_band_data(instr: str, clat: float, clon: float, acq_idx: int, view: str):
    """Return (data_array, cmap, default_vmin, default_vmax) for a non-RGB view."""
    d     = _site(_dkey(instr, clat, clon))
    acq   = d["channels"][acq_idx]
    blue, green, red = acq[:,:,0], acq[:,:,1], acq[:,:,2]
    nir, swir1, swir2 = acq[:,:,3], acq[:,:,4], acq[:,:,5]
    eps   = 1e-10

    if view == "ndvi":
        with np.errstate(invalid="ignore", divide="ignore"):
            data = np.where((nir + red) > 0, (nir - red) / (nir + red + eps), np.nan)
        return data, _NDVI_CMAP, 0.0, 0.8

    elif view == "ddr":
        return _delta_dr(d, acq_idx), "RdBu_r", -DDR_RANGE, DDR_RANGE

    elif view == "dr":
        with np.errstate(invalid="ignore", divide="ignore"):
            data = np.where((swir1 + swir2) > 0, (swir1 - swir2) / (swir1 + swir2 + eps), np.nan)
        valid = data[~np.isnan(data)]
        if len(valid):
            center = float(np.nanmedian(data))
            spread = max(float(np.percentile(np.abs(valid - center), 98)), 0.005)
        else:
            center, spread = 0.0, 0.1
        return data, "RdBu_r", center - spread, center + spread

    elif view == "zscore":
        MIN_ZSCORE_BG = 5
        yr_mask = (d["years"] == d["years"][acq_idx]).copy()
        yr_mask[acq_idx] = False
        # Background dR with cloudy pixels (cloud mask) removed; this date keeps all pixels
        dr_all = _dr_stack(d)
        with np.errstate(invalid="ignore", divide="ignore"):
            dr = np.where((swir1 + swir2) > 0, (swir1 - swir2) / (swir1 + swir2 + eps), np.nan)
        bg = dr_all[yr_mask]
        if bg.shape[0] < MIN_ZSCORE_BG:
            all_mask = np.ones(len(d["years"]), dtype=bool)
            all_mask[acq_idx] = False
            bg = dr_all[all_mask]
        if bg.shape[0] > 1:
            with warnings.catch_warnings():     # all-NaN (always cloudy) pixels are expected
                warnings.simplefilter("ignore", RuntimeWarning)
                bg_mean = np.nanmean(bg, axis=0)
                bg_std  = np.nanstd(bg,  axis=0)
            data = (dr - bg_mean) / np.where(bg_std > 1e-8, bg_std, 1e-8)
            data[np.isfinite(bg).sum(axis=0) < MIN_CLEAR_BG] = np.nan   # too few clear background dates
        else:
            data = np.zeros_like(dr)
        return data, "RdBu_r", -3.0, 3.0

    elif view in ("swir1", "swir2"):
        # Single SWIR band (S2 B11/B12, L8/9 B6/B7, L4/5 B5/B7) as greyscale reflectance, 2nd-98th
        # percentile of this scene, the same stretch as each RGB band
        data  = swir1 if view == "swir1" else swir2
        valid = data[np.isfinite(data)]
        if len(valid):
            vmin, vmax = (float(x) for x in np.percentile(valid, [2, 98]))
        else:
            vmin, vmax = 0.0, 0.5
        return data, "gray", vmin, max(vmax, vmin + 1e-3)

    elif view == "albedo":
        # Broadband shortwave albedo from TOA reflectance (Liang 2001, Landsat TM/ETM+ coefficients;
        # Sentinel-2 and Landsat 4/5 are already normalised to OLI). Fixed range so scenes compare.
        data = (0.356 * blue + 0.130 * red + 0.373 * nir + 0.085 * swir1 + 0.072 * swir2 - 0.0018)
        return data, "cividis", 0.0, 0.5

    elif view == "cloud":
        brightness = (blue + green + red) / 3.0
        data       = np.clip(brightness / 0.40, 0, 1)
        return data, _CLOUD_CMAP, 0.0, 1.0

    elif view == "cloudmask":
        if d.get("cloud_mask") is None:
            raise ValueError("No cloud mask for this scene")
        data = np.ma.filled(np.ma.asarray(d["cloud_mask"][acq_idx], dtype=float), np.nan)
        return data, _CLOUD_CMAP, 0.0, 1.0

    else:
        raise ValueError(f"Unknown view: {view!r}")


def render_all_views(instr: str, clat: float, clon: float, acq_idx: int):
    """Return (views_dict, view_ranges_dict) for one acquisition.

    views_dict      : {view_name: PIL.Image}
    view_ranges_dict: {view_name: {'vmin': float, 'vmax': float}}  (non-RGB views only)
    """
    d    = _site(_dkey(instr, clat, clon))
    acq  = d["channels"][acq_idx]
    blue, green, red = acq[:,:,0], acq[:,:,1], acq[:,:,2]

    views       = {}
    view_ranges = {}

    # RGB — true-colour, percentile stretched (no colormap range)
    views["rgb"] = Image.fromarray(
        np.stack([_pct_stretch(red), _pct_stretch(green), _pct_stretch(blue)], axis=-1)
    )

    # All colormapped views via shared helper
    vnames = ["zscore", "swir1", "swir2", "albedo", "ndvi"]
    if d.get("cloud_mask") is not None:
        vnames.append("cloudmask")
    for vname in vnames:
        data, cmap, vmin, vmax = _get_band_data(instr, clat, clon, acq_idx, vname)
        views[vname]       = _colormap(data, cmap, vmin, vmax)
        view_ranges[vname] = {"vmin": round(float(vmin), 8), "vmax": round(float(vmax), 8)}

    return views, view_ranges


def _to_b64(img: Image.Image) -> str:
    """Upscale 4× (nearest-neighbour) and base64-encode as PNG."""
    w, h = img.size
    img2 = img.resize((w * DISPLAY_SCALE, h * DISPLAY_SCALE), Image.NEAREST)
    buf  = io.BytesIO()
    img2.save(buf, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def _cloud_overlay(cloud_mask_2d) -> Image.Image:
    """Transparent RGBA image with cloud pixels tinted, for drawing over any view."""
    m    = np.ma.filled(np.ma.asarray(cloud_mask_2d, dtype=float), 0.0) >= 0.5
    rgba = np.zeros(m.shape + (4,), dtype=np.uint8)
    rgba[m] = (90, 200, 250, 140)          # light cyan, ~55% opacity
    return Image.fromarray(rgba, "RGBA")


def _scene_payload(sid: int, is_calibration: bool) -> dict:
    instr, clat, clon, acq_idx = scene_by_id[sid]
    d      = _site(_dkey(instr, clat, clon))
    year   = int(d["years"][acq_idx])
    month  = int(d["months"][acq_idx])
    day    = int(d["days"][acq_idx])
    H, W   = d["shape"][1], d["shape"][2]
    views, view_ranges = render_all_views(instr, clat, clon, acq_idx)
    return {
        "scene_id":       sid,
        "instrument":     instr,
        "clat":           round(clat, 6),
        "clon":           round(clon, 6),
        "acq_idx":        acq_idx,
        "date":           f"{year}-{month:02d}-{day:02d}",
        "is_calibration": is_calibration,
        "calibration":    (_cal_info(cal_key[scene_by_id[sid]])
                           if is_calibration and scene_by_id[sid] in cal_key else None),
        "img_width":      W * DISPLAY_SCALE,
        "img_height":     H * DISPLAY_SCALE,
        "orig_width":     W,
        "orig_height":    H,
        "resolution":     float(d["resolution"]),   # m per pixel, for the chip's map extent
        "images":         {k: _to_b64(v) for k, v in views.items()},
        "view_ranges":    view_ranges,
        "cloud_overlay":  (_to_b64(_cloud_overlay(d["cloud_mask"][acq_idx]))
                           if d.get("cloud_mask") is not None else None),
    }


# ── Database ──────────────────────────────────────────────────────────────────

def _get_db():
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    return conn


def _init_db():
    conn = _get_db()
    conn.executescript("""
        CREATE TABLE IF NOT EXISTS users (
            id         TEXT PRIMARY KEY,
            email      TEXT,
            expertise  INTEGER,
            created_at TEXT
        );
        CREATE TABLE IF NOT EXISTS labels (
            id             INTEGER PRIMARY KEY AUTOINCREMENT,
            user_id        TEXT,
            scene_id       INTEGER,
            instrument     TEXT,
            clat           REAL,
            clon           REAL,
            acq_idx        INTEGER,
            year           INTEGER,
            month          INTEGER,
            day            INTEGER,
            polygons       TEXT,
            no_plume       INTEGER,
            is_calibration INTEGER,
            created_at     TEXT,
            plume_ids      TEXT,     -- JSON, parallel to polygons: polygons with the same id are one plume
            time_spent_s   REAL,     -- scene shown -> submitted (wall clock)
            active_s       REAL,     -- of that, tab visible and no popup open
            scene_metrics  TEXT,     -- JSON snapshot of the scene's row in SCENE_METRICS_FILE
            FOREIGN KEY (user_id) REFERENCES users(id)
        );
        CREATE TABLE IF NOT EXISTS calibration_scores (
            id         INTEGER PRIMARY KEY AUTOINCREMENT,
            user_id    TEXT,
            scene_id   INTEGER,
            cal_index  INTEGER,
            phase      TEXT,
            cls        TEXT,
            expected   TEXT,
            answer     TEXT,
            correct    INTEGER,
            iou        REAL,
            created_at TEXT
        );
    """)
    # Databases made before these columns existed
    have = {r["name"] for r in conn.execute("PRAGMA table_info(labels)")}
    for col, typ in (("plume_ids", "TEXT"), ("time_spent_s", "REAL"), ("active_s", "REAL"),
                     ("scene_metrics", "TEXT")):
        if col not in have:
            conn.execute(f"ALTER TABLE labels ADD COLUMN {col} {typ}")
    conn.commit()
    conn.close()


# ── FastAPI app ───────────────────────────────────────────────────────────────

app = FastAPI(title="Methane Plume Labeler")


@app.on_event("startup")
async def startup():
    print(f"Loading imagery from: {IMAGERY_PATH.resolve()}")
    load_all_data()
    _load_scene_metrics()
    _init_db()
    print("Ready.")


# ── Pydantic models ───────────────────────────────────────────────────────────

class UserLogin(BaseModel):
    username:  str
    expertise: int          # 1 = methane researcher, 2 = GHG scientist, 3 = other
    email:     Optional[str] = None


class LabelSubmit(BaseModel):
    user_id:  str
    scene_id: int
    polygons: List[List[List[float]]]   # list of polygons; each polygon is [[x,y], ...]
    no_plume: bool                      # True if user explicitly sees no plume
    plume_ids: Optional[List[int]] = None   # parallel to polygons: same id = parts of one plume
    time_spent_s: Optional[float] = None    # scene shown -> submit, seconds
    active_s:     Optional[float] = None    # of that, with the tab visible and no popup open


# ── Endpoints ─────────────────────────────────────────────────────────────────

@app.post("/api/user/login")
async def user_login(body: UserLogin):
    body.username = body.username.strip()
    if not body.username:
        raise HTTPException(400, "Username cannot be empty")
    conn  = _get_db()
    user  = conn.execute("SELECT * FROM users WHERE id = ?", (body.username,)).fetchone()
    if not user:
        conn.execute(
            "INSERT INTO users (id, email, expertise, created_at) VALUES (?,?,?,?)",
            (body.username, body.email, body.expertise, datetime.utcnow().isoformat()),
        )
        conn.commit()
        is_new = True
    else:
        is_new = False
    n = conn.execute(
        "SELECT COUNT(*) FROM labels WHERE user_id = ?", (body.username,)
    ).fetchone()[0]
    conn.close()
    return {"user_id": body.username, "is_new": is_new, "labels_completed": n}


def _labeled_ids(conn, user_id: str) -> set:
    """Current scene ids of the scenes a user has labelled. Matched on the stored scene
    (instrument, clat, clon, acq_idx), not the stored scene_id: ids are positions in the shuffled
    list of every loaded scene, so they all change when files are added to the imagery folder."""
    out = set()
    for r in conn.execute("SELECT instrument, clat, clon, acq_idx FROM labels WHERE user_id = ?", (user_id,)):
        sid = scene_to_id.get((r["instrument"], r["clat"], r["clon"], r["acq_idx"]))
        if sid is not None:
            out.add(sid)
    return out


@app.get("/api/scene/next")
async def next_scene(user_id: str = Query(...)):
    conn = _get_db()
    labeled_ids = _labeled_ids(conn, user_id)
    n_cal_done = conn.execute(
        "SELECT COUNT(*) FROM labels WHERE user_id = ? AND is_calibration = 1", (user_id,)
    ).fetchone()[0]
    conn.close()

    # Serve calibration scenes first (in file order)
    if n_cal_done < len(cal_scenes):
        for scene_tuple in cal_scenes:
            sid = scene_to_id.get(scene_tuple)
            if sid is not None and sid not in labeled_ids and sid not in invalid_ids:
                return _scene_payload(sid, is_calibration=True)

    # Then random unlabeled scene (excluding calibration scenes)
    cal_ids   = {scene_to_id[s] for s in cal_scenes if s in scene_to_id}
    available = [sid for sid in (serve_ids if serve_ids is not None else range(len(scene_index)))
                 if sid not in labeled_ids and sid not in cal_ids
                 and sid not in invalid_ids]
    if not available:
        return {"done": True, "message": "You've labeled every available scene — thank you!"}

    return _scene_payload(random.choice(available), is_calibration=False)


@app.post("/api/label")
async def submit_label(body: LabelSubmit):
    if body.scene_id not in scene_by_id:
        raise HTTPException(404, "Unknown scene_id")
    instr, clat, clon, acq_idx = scene_by_id[body.scene_id]
    d      = site_meta[_dkey(instr, clat, clon)]   # dates only: no need to read the pixels
    year   = int(d["years"][acq_idx])
    month  = int(d["months"][acq_idx])
    day    = int(d["days"][acq_idx])
    is_cal = int(scene_by_id[body.scene_id] in cal_set)
    plume_ids = body.plume_ids if body.plume_ids and len(body.plume_ids) == len(body.polygons) else None
    secs = lambda v: round(min(max(float(v), 0.0), 86400.0), 2) if v is not None and np.isfinite(v) else None
    metrics = _metrics_for(body.scene_id)

    conn = _get_db()
    conn.execute(
        """INSERT INTO labels
           (user_id, scene_id, instrument, clat, clon, acq_idx,
            year, month, day, polygons, no_plume, is_calibration, created_at,
            plume_ids, time_spent_s, active_s, scene_metrics)
           VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
        (body.user_id, body.scene_id, instr, clat, clon, acq_idx,
         year, month, day, json.dumps(body.polygons),
         int(body.no_plume), is_cal, datetime.utcnow().isoformat(),
         json.dumps(plume_ids) if plume_ids is not None else None,
         secs(body.time_spent_s), secs(body.active_s),
         json.dumps(metrics) if metrics is not None else None),
    )
    conn.commit()
    out = {"success": True}
    entry = cal_key.get(scene_by_id[body.scene_id]) if is_cal else None
    if entry is not None:
        sc = _score_calibration(entry, body.polygons, body.no_plume)
        conn.execute(
            """INSERT INTO calibration_scores
               (user_id, scene_id, cal_index, phase, cls, expected, answer, correct, iou, created_at)
               VALUES (?,?,?,?,?,?,?,?,?,?)""",
            (body.user_id, body.scene_id, entry["index"], entry["phase"], entry["cls"], sc["expected"],
             sc["answer"], int(sc["correct"]), sc["iou"], datetime.utcnow().isoformat()))
        conn.commit()
        out["calibration"] = _cal_info(entry)
        if entry["phase"] == "training":     # answers are shown in training only
            out["feedback"] = dict(sc, explanation=entry["explanation"], cls=entry["cls"],
                                   outlines=entry["outlines"])
        n_cal = conn.execute("SELECT COUNT(*) FROM labels WHERE user_id = ? AND is_calibration = 1",
                             (body.user_id,)).fetchone()[0]
        n_servable = sum(1 for t in cal_scenes if scene_to_id.get(t) is not None
                         and scene_to_id[t] not in invalid_ids)
        out["calibration_complete"] = n_cal >= n_servable
    n = conn.execute(
        "SELECT COUNT(*) FROM labels WHERE user_id = ?", (body.user_id,)
    ).fetchone()[0]
    conn.close()
    out["labels_completed"] = n
    return out


@app.get("/api/calibration/summary")
async def calibration_summary(user_id: str = Query(...)):
    """Training and test results for one labeller (latest answer per scene)."""
    conn = _get_db()
    rows = [dict(r) for r in conn.execute(
        """SELECT * FROM calibration_scores WHERE id IN
           (SELECT MAX(id) FROM calibration_scores WHERE user_id = ? GROUP BY cal_index)""",
        (user_id,)).fetchall()]
    conn.close()
    out = {}
    for phase in ("training", "test"):
        r = [x for x in rows if x["phase"] == phase]
        pl = [x for x in r if x["expected"] == "plume"]
        nop = [x for x in r if x["expected"] == "no plume"]
        ious = [x["iou"] for x in pl if x["iou"] is not None]
        out[phase] = {
            "n": len(r), "correct": sum(x["correct"] for x in r),
            "plumes_found": sum(x["correct"] for x in pl), "plumes": len(pl),
            "no_plume_correct": sum(x["correct"] for x in nop), "no_plumes": len(nop),
            "mean_iou": round(float(np.mean(ious)), 3) if ious else None, "n_iou": len(ious)}
    return out


@app.get("/api/calibration/review")
async def calibration_review(user_id: str = Query(...), phase: str = Query("test")):
    """One labeller's answers for each calibration scene of a phase (latest answer per scene), with
    the reference outlines, explanation and the labeller's own polygons, for the end-of-test review.
    Images come from /api/scene/{scene_id}/view/{view}.png."""
    conn = _get_db()
    rows = [dict(r) for r in conn.execute(
        """SELECT * FROM calibration_scores WHERE id IN
           (SELECT MAX(id) FROM calibration_scores WHERE user_id = ? AND phase = ? GROUP BY cal_index)
           ORDER BY cal_index""", (user_id, phase)).fetchall()]
    # Scenes found by their place in the answer key (cal_index), not the stored scene_id, which
    # changes whenever files are added to the imagery folder (see _labeled_ids)
    by_index = {e["index"]: (scene, e) for scene, e in cal_key.items()}
    items = []
    for r in rows:
        if r["cal_index"] not in by_index:
            continue
        scene, e = by_index[r["cal_index"]]
        sid = scene_to_id.get(scene)
        if sid is None:
            continue
        lab = conn.execute(
            """SELECT polygons FROM labels WHERE user_id = ? AND instrument = ? AND clat = ? AND clon = ?
               AND acq_idx = ? ORDER BY id DESC LIMIT 1""", (user_id, *scene)).fetchone()
        info = _cal_info(e)
        items.append({
            "scene_id": sid, "number": info["phase_index"] + 1, "cls": e["cls"],
            "instrument": e["instr"], "date": e["date"], "width": e["width"], "height": e["height"],
            "expected": r["expected"], "answer": r["answer"], "correct": bool(r["correct"]), "iou": r["iou"],
            "explanation": e["explanation"], "outlines": e["outlines"],
            "polygons": json.loads(lab["polygons"]) if lab and lab["polygons"] else [],
        })
    conn.close()
    return {"phase": phase, "items": items}


_PNG_VIEWS = {"zscore", "swir1", "swir2", "albedo", "ndvi", "cloudmask"}

@app.get("/api/scene/{scene_id}/view/{view}.png", include_in_schema=False)
async def scene_view_png(scene_id: int, view: str):
    """One view of one scene as a PNG at the chip's own resolution (the browser scales it up)."""
    if scene_id not in scene_by_id or view not in _PNG_VIEWS | {"rgb"}:
        raise HTTPException(404, "Unknown scene or view")
    instr, clat, clon, acq_idx = scene_by_id[scene_id]
    if view == "rgb":
        acq = _site(_dkey(instr, clat, clon))["channels"][acq_idx]
        img = Image.fromarray(np.stack([_pct_stretch(acq[:, :, k]) for k in (2, 1, 0)], axis=-1))
    else:
        try:
            data, cmap, vmin, vmax = _get_band_data(instr, clat, clon, acq_idx, view)
        except ValueError as e:
            raise HTTPException(404, str(e))
        img = _colormap(data, cmap, vmin, vmax)
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    return Response(buf.getvalue(), media_type="image/png", headers={"Cache-Control": "private, max-age=3600"})


@app.get("/api/stats")
async def stats():
    conn = _get_db()
    n_labels = conn.execute("SELECT COUNT(*) FROM labels").fetchone()[0]
    n_users  = conn.execute("SELECT COUNT(*) FROM users").fetchone()[0]
    conn.close()
    return {
        "total_labels": n_labels,
        "total_users":  n_users,
        "total_scenes": (len(serve_ids - invalid_ids) + len(cal_scenes) if serve_ids is not None
                         else len(scene_index) - len(invalid_ids)),
    }


@app.get("/api/export/labels")
async def export_labels():
    """Download all labels and user metadata as JSON. Public (linked from the page), so users'
    email addresses are left out; they are in the database on the server."""
    conn   = _get_db()
    labels = [dict(r) for r in conn.execute("SELECT * FROM labels ORDER BY created_at").fetchall()]
    users  = [dict(r) for r in conn.execute(
        "SELECT id, expertise, created_at FROM users ORDER BY created_at").fetchall()]
    scores = [dict(r) for r in conn.execute("SELECT * FROM calibration_scores ORDER BY created_at").fetchall()]
    conn.close()
    return {"labels": labels, "users": users, "calibration_scores": scores,
            "exported_at": datetime.utcnow().isoformat()}


# Static files — must be mounted last
_static_dir = Path(__file__).parent / "static"

@app.get("/", include_in_schema=False)
async def index():
    return FileResponse(_static_dir / "index.html")

app.mount("/static", StaticFiles(directory=str(_static_dir)), name="static")
