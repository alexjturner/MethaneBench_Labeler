#!/usr/bin/env python
"""
Contact sheets for reviewing a scene list: for each scene, the RGB and Methane
(z-score) views exactly as the labeler renders them (app.render_all_views), with
the list's class, expected answer, flux, sensor, date, country and cloud.

Published plume delineations for the same sensor and date are drawn on the
Methane view (outlines placed with a local flat projection about the chip centre,
good to a few pixels at the chip edge):
    black    MARS-S2L analyst plume outlines (validated_images_all.csv, `plume`)
    magenta  He et al. 2024 hand-labelled masks (augmented_labelled_data, pos_labeller_*__0.npz;
             each mask pixel has its own lat/lon)

Reads a CSV written by build_lists.py (lists/calibration.csv, labelling.csv, hold.csv).
Writes <out>/<list name>_<n>.png (16 scenes per sheet) and <out>/provenance.json.

Usage:
    pixi run python data_processing/review_sheet.py lists/calibration.csv
    pixi run python data_processing/review_sheet.py lists/labelling.csv --max 64 --seed 1
"""

import argparse, csv, json, os, random, subprocess, sys, warnings
from datetime import datetime, timezone
from pathlib import Path

import math, re
from collections import defaultdict

import numpy as np
import netCDF4 as nc
from PIL import Image, ImageDraw

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))
PLOTS = Path("/home/disk/hermes00/hikarim/MethaneBench_Labeler/plots/review_sheet")
DATA = Path("/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies")
MARS_SENSOR = {"S2A": "sentinel2", "S2B": "sentinel2", "S2C": "sentinel2", "LC08": "landsat_89", "LC09": "landsat_89"}
HE_SENSOR = {"S2": "sentinel2", "L8": "landsat_89", "L5": "landsat_45"}
HE_NAME = re.compile(r"(\w+?)_(-?[\d.]+)Ex(-?[\d.]+)N_(\d{8})_")
COLOURS = {"mars": (0, 0, 0), "he2024": (230, 0, 230)}


def wkt_rings(w: str) -> list:
    """Outer rings of a WKT POLYGON / MULTIPOLYGON as [(lon array, lat array)]."""
    out = []
    for part in re.findall(r"\(\(([^()]*)\)", w):
        xy = np.array([[float(a) for a in pt.split()] for pt in part.split(",")])
        out.append((xy[:, 0], xy[:, 1]))
    return out


def mars_outlines(wanted: set) -> dict:
    """(sensor, date) -> [(lat, lon, rings)] for MARS plume images on the wanted (sensor, date)s."""
    import csv as _csv
    _csv.field_size_limit(10 ** 9)
    out = defaultdict(list)
    with open(DATA / "mars_s2l/meta/validated_images_all.csv") as f:
        for r in _csv.DictReader(f):
            k = (MARS_SENSOR.get(r["satellite"]), r["tile_date"][:10])
            if r["isplume"] == "True" and k in wanted and r["plume"].strip():
                out[k].append((float(r["lat"]), float(r["lon"]), wkt_rings(r["plume"])))
    return out


def bilinear(a: np.ndarray, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
    r0 = np.clip(np.floor(rows).astype(int), 0, a.shape[0] - 2)
    c0 = np.clip(np.floor(cols).astype(int), 0, a.shape[1] - 2)
    fr, fc = rows - r0, cols - c0
    return (a[r0, c0] * (1 - fr) * (1 - fc) + a[r0 + 1, c0] * fr * (1 - fc)
            + a[r0, c0 + 1] * (1 - fr) * fc + a[r0 + 1, c0 + 1] * fr * fc)


def he_outlines(wanted: set) -> dict:
    """(sensor, date) -> [(lat, lon, rings)] from He et al. masks (contours traced with contourpy,
    vertices placed with the mask's own per-pixel lat/lon)."""
    import contourpy
    out = defaultdict(list)
    for f in sorted((DATA / "he2024/masks").rglob("*__0.npz")):
        m = HE_NAME.search(f.name)
        if not m or m[1] not in HE_SENSOR:
            continue
        k = (HE_SENSOR[m[1]], f"{m[4][:4]}-{m[4][4:6]}-{m[4][6:]}")
        if k not in wanted:
            continue
        z = np.load(f)
        mask, lat, lon = (np.squeeze(np.asarray(z[v], dtype=float)) for v in ("mask", "lat", "lon"))
        if lat.ndim == 1:
            lat, lon = np.meshgrid(lat, lon, indexing="ij")
        if not mask.any():
            continue
        rings = []
        for line in contourpy.contour_generator(z=mask).lines(0.5):
            rows, cols = line[:, 1], line[:, 0]
            rings.append((bilinear(lon, rows, cols), bilinear(lat, rows, cols)))
        out[k].append((float(m[3]), float(m[2]), rings))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=Path)
    ap.add_argument("--out", type=Path, default=None, help=f"default: {PLOTS}/<list name>")
    ap.add_argument("--max", type=int, default=0, help="random sample of this many scenes (0 = all, in list order)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tile", type=int, default=220)
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    os.environ.setdefault("MPLCONFIGDIR", "/tmp")
    import app

    rows = list(csv.DictReader(open(args.csv)))
    if args.max and len(rows) > args.max:
        rows = random.Random(args.seed).sample(rows, args.max)
    out = args.out or PLOTS / args.csv.stem
    out.mkdir(parents=True, exist_ok=True)
    wanted = {(r["instr"], r["date"]) for r in rows}
    outlines = {"mars": mars_outlines(wanted), "he2024": he_outlines(wanted)}
    n_drawn = defaultdict(int)
    T, tiles = args.tile, []
    for k, r in enumerate(rows):
        with nc.Dataset(r["path"]) as ds:
            ch = np.ma.filled(ds["channels"][:].astype(np.float32), np.nan)
            cm = ds["cloud_mask"][:] if "cloud_mask" in ds.variables else None
            y, m, d = (ds[v][:].astype(int) for v in ("year", "month", "day"))
            clat, clon, res = float(ds["clat"][0]), float(ds["clon"][0]), float(ds["resolution"][0])
        key = app._dkey(r["instr"], clat, clon)
        app._site_cache[key] = dict(channels=ch, years=y, months=m, days=d, clat=clat, clon=clon, resolution=res,
                                    instrument=r["instr"], cloud_mask=cm)
        views, _ = app.render_all_views(r["instr"], clat, clon, int(r["acq"]))
        app._site_cache.pop(key, None)
        tile = Image.new("RGB", (2 * T, T + 34), "white")
        tile.paste(views["rgb"].resize((T, T)), (0, 34))
        tile.paste(views["zscore"].convert("RGB").resize((T, T)), (T, 34))
        dr = ImageDraw.Draw(tile)
        fl = f" {float(r['flux']) / 1000:.1f} t/h" if r.get("flux") else ""
        dr.text((3, 2), f"#{k + 1} {r.get('class') or ''} | {r['expected'] or 'unlabelled'}{fl}", fill="black")
        dr.text((3, 16), f"{r['instr']} {r['date']} {r['country'][:18]} cloud {float(r['cloud']):.0%}", fill="black")
        H, W = ch.shape[1:3]
        sc = T / W
        for src, by in outlines.items():
            drew = False
            for la, lo, rings in by.get((r["instr"], r["date"]), []):
                if abs(la - clat) * 111 > 3 or abs(lo - clon) * 111 * math.cos(math.radians(clat)) > 3:
                    continue
                for lon, lat in rings:
                    col = W / 2 + (lon - clon) * 111320 * math.cos(math.radians(clat)) / res
                    row = H / 2 - (lat - clat) * 110570 / res
                    pts = [(T + x * sc, 34 + y * sc) for x, y in zip(col, row)]
                    if len(pts) > 1:
                        dr.line(pts + pts[:1], fill=COLOURS[src], width=2)
                        drew = True
            n_drawn[src] += drew
        c = T // 2                                   # chip centre on the Methane view
        dr.line([(T + c - 4, 34 + c), (T + c + 4, 34 + c)], fill="black")
        dr.line([(T + c, 30 + c), (T + c, 38 + c)], fill="black")
        tiles.append(tile)
    cols, per, written = 4, 16, []
    for p in range(0, len(tiles), per):
        page = tiles[p:p + per]
        n_rows = (len(page) + cols - 1) // cols
        sheet = Image.new("RGB", (cols * 2 * T + (cols - 1) * 10, n_rows * (T + 44)), "white")
        for i, t in enumerate(page):
            sheet.paste(t, ((i % cols) * (2 * T + 10), (i // cols) * (T + 44)))
        f = out / f"{args.csv.stem}_{p // per + 1}.png"
        sheet.save(f)
        written.append(f.name)
    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True).stdout)
    (out / "provenance.json").write_text(json.dumps(dict(
        script="data_processing/review_sheet.py", args={k: str(v) for k, v in vars(args).items()},
        input=str(args.csv.resolve()), n_scenes=len(rows), outputs=written, git_commit=commit,
        scenes_with_outlines=dict(n_drawn),
        git_dirty=dirty, created=datetime.now(timezone.utc).isoformat(timespec="seconds")), indent=2))
    print(f"{len(rows)} scenes -> {out} ({', '.join(written)}); scenes with outlines: "
          + ", ".join(f"{k} {v}" for k, v in n_drawn.items()))


if __name__ == "__main__":
    main()
