#!/usr/bin/env python
"""
Build the lists the labeler serves, from imagery already pulled:

    lists/calibration.txt   <= --n-cal scenes shown to every labeller first, ordered from easy to
                            hard: a mix of the PI's sites and tiers 1 / 2 / 6, partly cloudy scenes
                            and an "ambiguous" scene (no plume, but the Methane layer lights up)
    lists/labelling.txt     the main list: labelled scenes at known emitter sites, shuffled, with no
                            country above --max-country-frac of the list; plus scenes at the PI's
                            sites that have no dated reference label (the PI's "TBD" sites and basin
                            points with no cited emitter), up to --per-site per site and sensor,
                            outside the country cap. These are never in the calibration list
    lists/hold.txt          unlabelled clear scenes at known emitter sites (not served)
    lists/pool.csv          every scene the lists could use (labelled scenes at known emitter sites, scenes
                            at the PI's unlabelled sites), with the list each went to ("" = not used);
                            for eda_coverage.py
    lists/*.csv             one row per scene with its features, for review
    <deploy>/<sensor>/      symlinks to every file the lists use (IMAGERY_PATH for the app)

Scenes and answers
    Every acquisition in the pulled files (--pulls) gets the chip-level reference answer of
    build_calibration_v2.py (plume if any reference location in the 4 x 4 km chip has a plume
    that day; no plume only if all say no plume and one is within 1 km of the centre). One file
    is used per sensor and location (files within 1 km are the same location): the one with
    most labelled acquisitions. Scenes the app would skip (> 50 % cloud or invalid pixels) are
    not used.

Carbon Mapper plumes (MethaneS2CM, cm_overpasses.py) are soft references ("carbonmapper" in sources):
Carbon Mapper saw a plume that day, but it may be too small or too far in time from the overpass to
show. Scenes whose only reference is Carbon Mapper are never used for calibration.

Known emitter site: the chip has at least one labelled plume (any sensor, any date).
    Tier 1: plume on >= 30 % of labelled dates (and >= 3), tier 2: other emitter sites,
    tier 6: no plumes (MARS sites analysts checked), "PI" if within 2 km of a PI site.

Calibration difficulty (scene features from the app's own Methane z-score layer):
    visibility  for MARS plumes: contrast inside MARS's plume outline in units of background noise,
                (mean z inside - median z outside) / (1.4826 * MAD outside). Same formula as
                compare_layers.py, which shows our layer and MARS's own enhancement agree on it
                (Spearman 0.59 over 720 Landsat plumes)
    signal      99th percentile of z over the chip minus the chip median
    Only scenes with no scene-wide shift (|chip median z| <= --max-offset), < 5 % water and <= 2 %
    missing pixels are used, one per site, and never two of the same sensor and date within 10 km.
    MARS-outlined plumes must reach within 600 m of the chip centre (the source) with >= 90 % of
    the outline on the chip.
    easy    obvious plume (the most visible, >= --vis-obvious, < 5 % cloud); clean no plume (bottom
            third of signal)
    medium  moderate plume (--vis-moderate to --vis-obvious); rate unknown plume (no MARS outline, no
            flux); no plume with some signal (middle third)
    hard    subtle plume (--vis-subtle to --vis-moderate); Landsat 4/5 plume; partly cloudy (15-50 %)
            plume (visibility >= --vis-subtle) / no plume. Plumes below --vis-subtle (barely visible
            in our layer) are not used.
    ambiguous  analyst-checked (MARS) no plume in the top 1 % of signal
    One scene per site in the calibration list; within a class the PI's sites and tiers 1 / 2 / 6
    take turns, then countries.

Usage:
    pixi run python data_processing/build_lists.py --deploy $DATA/deploy
    # keep the calibration list as it is (e.g. after new reference labels):
    pixi run python data_processing/build_lists.py --deploy $DATA/deploy --keep-calibration lists/calibration.csv
"""

import argparse, csv, json, math, random, re, sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import netCDF4 as nc

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO))

DATA = Path("/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies")
PULLS = ["calibration_v2/imagery", "mars_s2l/imagery_full", "controlled_releases/imagery", "varon2021/imagery",
         "he2024/imagery", "he2024/labels_imagery", "irakulis-loitxate2022/imagery", "methanes2cm/imagery"]
HALF_KM, CENTER_KM = 2.0, 1.0


def km(a_lat, a_lon, b_lat, b_lon):
    return math.hypot((a_lat - b_lat) * 111.0, (a_lon - b_lon) * 111.0 * math.cos(math.radians(a_lat)))


# ── per-file features (run in worker processes) ───────────────────────────────

def parse_wkt(w: str) -> list:
    """Outer rings of a WKT POLYGON / MULTIPOLYGON as [(lon array, lat array)]."""
    rings = []
    for part in re.findall(r"\(\(([^()]*)\)", w):      # first ring of each polygon
        xy = np.array([[float(a) for a in pt.split()] for pt in part.split(",")])
        rings.append((xy[:, 0], xy[:, 1]))
    return rings


def file_features(job):
    """Dates, cloud and invalid fractions for every acquisition, and Methane-layer features
    (the app's own z-score layer) for the acquisitions in job['score']:
        offset    median z over the chip (scene-wide shift)
        signal    99th percentile of z over the chip, minus the offset
        visible   plume contrast: (mean z inside the MARS outline(s) - median z outside) / robust std
                  outside (1.4826 * MAD); MARS plumes only
        water     fraction of pixels with NIR reflectance < 0.05"""
    import warnings
    warnings.filterwarnings("ignore")
    import app
    from matplotlib.path import Path as MPath
    path, instr, score, polys = job["path"], job["instr"], job["score"], job["polys"]
    with nc.Dataset(path) as ds:
        ch = np.ma.filled(ds["channels"][:].astype(np.float32), np.nan)
        cm = ds["cloud_mask"][:] if "cloud_mask" in ds.variables else None
        y, m, d = (ds[k][:].astype(int) for k in ("year", "month", "day"))
        clat, clon, res = float(ds["clat"][0]), float(ds["clon"][0]), float(ds["resolution"][0])
    days = [f"{a:04d}-{b:02d}-{c:02d}" for a, b, c in zip(y, m, d)]
    cloud = app._cloud_fraction(cm) if cm is not None else np.zeros(len(days))
    invalid = app._invalid_fraction(ch)
    key = app._dkey(instr, clat, clon)
    app._site_cache[key] = dict(channels=ch, years=y, months=m, days=d, clat=clat, clon=clon, resolution=res,
                                instrument=instr, cloud_mask=cm)
    H, W = ch.shape[1:3]
    pix = np.stack(np.mgrid[:H, :W][::-1], -1).reshape(-1, 2) + 0.5        # (col, row) pixel centres
    feats = {}
    for i in score:
        z, *_ = app._get_band_data(instr, clat, clon, i, "zscore")
        ok = np.isfinite(z)
        f = dict(offset=float("nan"), signal=float("nan"), visible=float("nan"), centre_m=float("nan"),
                 inchip=float("nan"), water=float(np.nanmean(ch[i][..., 3] < 0.05)))
        if ok.sum() >= 100:
            off = float(np.nanmedian(z))
            f.update(offset=off, signal=float(np.nanpercentile(z, 99)) - off)
            if str(i) in polys:
                mask = np.zeros(H * W, bool)
                n_in = n_all = 0
                for lon, lat in polys[str(i)]:
                    # local flat projection about the chip centre (chip is centred on clat, clon)
                    col = W / 2 + (lon - clon) * 111320 * math.cos(math.radians(clat)) / res
                    row = H / 2 - (lat - clat) * 110570 / res
                    mask |= MPath(np.c_[col, row]).contains_points(pix)
                    n_in += int(np.sum((col >= 0) & (col <= W) & (row >= 0) & (row <= H)))
                    n_all += len(col)
                mask = mask.reshape(H, W)
                if mask.any():      # nearest outline pixel to the chip centre, and share of outline on the chip
                    rr, cc = np.nonzero(mask)
                    f["centre_m"] = float(np.min(np.hypot(rr + 0.5 - H / 2, cc + 0.5 - W / 2)) * res)
                f["inchip"] = n_in / n_all if n_all else float("nan")
                mask &= ok
                out = ~mask & ok
                if mask.sum() >= 5 and out.sum() >= 100:
                    # plume contrast in units of background noise (same formula as compare_layers.py
                    # and the MARS-side mars_mbmp_contrast.py)
                    med = float(np.median(z[out]))
                    rstd = 1.4826 * float(np.median(np.abs(z[out] - med)))
                    if rstd > 0:
                        f["visible"] = (float(z[mask].mean()) - med) / rstd
        feats[i] = f
    app._site_cache.pop(key, None)
    return dict(path=str(path), days=days, cloud=[float(c) for c in cloud],
                invalid=[float(c) for c in invalid], feats=feats, clat=clat, clon=clon)


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--deploy", type=Path, required=True, help="folder of symlinks to write (IMAGERY_PATH)")
    ap.add_argument("--out", type=Path, default=REPO / "lists")
    ap.add_argument("--n-cal", default=50, type=int)
    ap.add_argument("--per-site", default=12, type=int, help="max scenes per site and sensor in the main list")
    ap.add_argument("--max-country-frac", default=0.15, type=float)
    ap.add_argument("--hold-per-site", default=4, type=int)
    ap.add_argument("--workers", default=4, type=int)
    ap.add_argument("--vis-obvious", default=3.0, type=float, help="plume contrast for 'obvious' (default 3)")
    ap.add_argument("--vis-moderate", default=2.0, type=float, help="plume contrast for 'moderate' (default 2)")
    ap.add_argument("--vis-subtle", default=1.0, type=float,
                    help="plumes below this contrast are not used in calibration (default 1)")
    ap.add_argument("--max-offset", default=0.5, type=float,
                    help="calibration: skip scenes whose Methane layer is shifted by more than this (median z)")
    ap.add_argument("--keep-calibration", type=Path,
                    help="calibration.csv of an earlier run: keep exactly these scenes (order, class, level)")
    ap.add_argument("--seed", default=0, type=int)
    args = ap.parse_args()
    rng = random.Random(args.seed)

    import build_calibration_v2 as b2
    from geo import country as geo_country
    D = args.data
    refs = (b2.load_mars(D / "mars_s2l/meta/validated_images_all.csv")
            + b2.load_he_l5(D / "he2024/meta/L5_detections.csv")
            + b2.load_he_labels(D / "he2024/meta/augmented_labelled_data_filelist.txt")
            + b2.load_target_file(D / "irakulis-loitxate2022/targets/irakulis_targets.txt", "irakulis2022",
                                  "Turkmenistan", "Oil and Gas")
            + b2.load_target_file(D / "varon2021/targets/varon_targets.txt", "varon2021", sector="Oil and Gas")
            + b2.load_target_file(D / "controlled_releases/targets/release_targets.txt", "releases",
                                  "United States of America", "Controlled Releases")
            # Carbon Mapper plumes with a same-day overpass (cm_overpasses.py): soft references
            + (b2.load_target_file(D / "methanes2cm/targets/methanes2cm_targets.txt", "carbonmapper")
               if (D / "methanes2cm/targets/methanes2cm_targets.txt").exists() else []))
    idx = b2.RefIndex(refs)
    mars_locs = {}
    for r in refs:
        if r["source"] == "mars":
            mars_locs[r["loc"]] = r
    pi_sites = b2.load_pi(REPO / "calibration_scenes.txt")

    # emission sector of a site: MARS / study sectors, else the Carbon Mapper catalogue's (IPCC) sector
    cm_sec = []
    if (D / "methanes2cm/targets/overpasses.csv").exists():
        with open(D / "methanes2cm/targets/overpasses.csv") as fh:
            cm_sec = [(float(r["lat"]), float(r["lon"]), r["sector"]) for r in csv.DictReader(fh)]

    def norm_sector(v):
        # "Other": Carbon Mapper's Other, Livestock (4B) and Energy Industries (1A1) sectors
        v = (v or "").lower()
        return ("Oil and Gas" if "oil" in v else "Coal" if "coal" in v else "Waste" if "waste" in v else
                "Controlled release" if "release" in v else
                "Other" if any(k in v for k in ("other", "livestock", "energy industries")) else "")

    def sector_of(lat, lon, near, pi):
        for r in near:
            if norm_sector(r["sector"]):
                return norm_sector(r["sector"])
        hits = sorted((km(lat, lon, a, b), norm_sector(c)) for a, b, c in cm_sec if abs(a - lat) < 0.05)
        cm = next((c for d, c in hits if d < 2 and c), "")
        if cm:
            return cm
        if pi:      # the PI's site names: coal basins, one landfill, the rest oil and gas fields / basins
            return "Coal" if "coal" in pi.lower() else "Waste" if "landfill" in pi.lower() else "Oil and Gas"
        return "unknown"

    # country: MARS's own country at a MARS location (within 2 km; the analysts' attribution, which
    # the 1:50m borders can't overrule near a border), else the Natural Earth border the site is in
    # (offshore: the nearest coast)
    ne_name = {"Syrian Arab Republic": "Syria", "Iran (Islamic Republic of)": "Iran", "Russian Federation": "Russia"}

    def country_of(lat, lon):
        best = min(mars_locs.values(), key=lambda r: km(lat, lon, r["lat"], r["lon"]))
        if km(lat, lon, best["lat"], best["lon"]) < 2 and best["country"] not in ("", "Offshore", "unknown"):
            return ne_name.get(best["country"], best["country"])
        return geo_country(lat, lon)

    # files of all pulls, one per sensor and location
    files = []
    for p in PULLS:
        for f in sorted((D / p / "normalized").glob("*/*.nc")):
            with nc.Dataset(f) as ds:
                files.append(dict(path=f, instr=f.parent.name, pull=p, lat=float(ds["clat"][0]),
                                  lon=float(ds["clon"][0]),
                                  days=[f"{int(a):04d}-{int(b):02d}-{int(c):02d}" for a, b, c in
                                        zip(ds["year"][:], ds["month"][:], ds["day"][:])]))
    for f in files:
        f["labs"] = idx.chip_labels(f["lat"], f["lon"], HALF_KM, CENTER_KM)
        f["n_lab"] = sum((f["instr"], d) in f["labs"] for d in f["days"])
    # with --keep-calibration the kept scenes' own files win their location (so the kept scenes exist)
    kept_paths = set()
    if args.keep_calibration:
        with open(args.keep_calibration) as fh:
            kept_paths = {r["path"] for r in csv.DictReader(fh)}
    chosen = []
    for f in sorted(files, key=lambda f: (str(f["path"]) not in kept_paths, -f["n_lab"])):
        if not any(c["instr"] == f["instr"] and km(c["lat"], c["lon"], f["lat"], f["lon"]) < 1 for c in chosen):
            chosen.append(f)
    print(f"{len(files)} files in {len(PULLS)} pulls -> {len(chosen)} sensor-locations")

    # sites (locations across sensors, 1 km) and their tiers
    sites = []
    for f in chosen:
        s = next((s for s in sites if km(s["lat"], s["lon"], f["lat"], f["lon"]) < 1), None)
        if s is None:
            sites.append(s := dict(lat=f["lat"], lon=f["lon"], files=[]))
        s["files"].append(f)
    for k, s in enumerate(sites):
        s["pi"] = next((p["header"] for p in pi_sites if km(p["lat"], p["lon"], s["lat"], s["lon"]) < 2), "")
        labs = idx.chip_labels(s["lat"], s["lon"], HALF_KM, CENTER_KM)
        n_p, n = sum(v["plume"] for v in labs.values()), len(labs)
        near = [r for r in idx.near(s["lat"], s["lon"], HALF_KM)]
        s.update(id=k, n_plume=n_p, n_lab=n, known=n_p > 0, country=country_of(s["lat"], s["lon"]),
                 name=next((r["note"] for r in near if r["source"] == "mars"), near[0]["note"] if near else ""),
                 sector=sector_of(s["lat"], s["lon"], near, s["pi"]),
                 tier=1 if n_p >= 3 and n_p / max(n, 1) >= 0.3 else 2 if n_p else 6)
        for f in s["files"]:
            f["site"] = s
    print(f"{len(sites)} sites: {sum(s['known'] for s in sites)} known emitter sites, "
          f"{sum(not s['known'] for s in sites)} with no plumes; {sum(bool(s['pi']) for s in sites)} at PI sites")

    # MARS plume outlines by (sensor, date), for the visibility of each MARS plume in our layer
    sens = {"S2A": "sentinel2", "S2B": "sentinel2", "S2C": "sentinel2", "LC08": "landsat_89", "LC09": "landsat_89"}
    outlines = defaultdict(list)
    with open(D / "mars_s2l/meta/validated_images_all.csv") as fh:
        for r in csv.DictReader(fh):
            if r["isplume"] == "True" and r["satellite"] in sens and r["plume"].strip():
                outlines[(sens[r["satellite"]], r["tile_date"][:10])].append(
                    (float(r["lat"]), float(r["lon"]), r["plume"]))

    # features (cloud, invalid, Methane-layer features for labelled acquisitions)
    jobs = []
    for f in chosen:
        score, polys = [], {}
        for i, d in enumerate(f["days"]):
            lab = f["labs"].get((f["instr"], d))
            if lab is None:
                continue
            score.append(i)
            if lab["plume"]:
                rings = [rg for la, lo, w in outlines.get((f["instr"], d), [])
                         if abs(la - f["lat"]) * 111 < HALF_KM and abs(lo - f["lon"]) * 111 * math.cos(math.radians(la)) < HALF_KM
                         for rg in parse_wkt(w)]
                if rings:
                    polys[str(i)] = rings
        jobs.append(dict(path=str(f["path"]), instr=f["instr"], score=score, polys=polys))
    with ProcessPoolExecutor(args.workers) as pool:
        feats = list(pool.map(file_features, jobs, chunksize=4))
    for f, ft in zip(chosen, feats):
        f.update(cloud=ft["cloud"], invalid=ft["invalid"], feats=ft["feats"])

    # scene table
    scenes = []
    for f in chosen:
        s = f["site"]
        for i, d in enumerate(f["days"]):
            if f["cloud"][i] > 0.5 or f["invalid"][i] > 0.5:
                continue
            lab = f["labs"].get((f["instr"], d))
            scenes.append(dict(instr=f["instr"], lat=f["lat"], lon=f["lon"], acq=i, date=d, path=f["path"],
                               site=s["id"], country=s["country"], sector=s["sector"], tier=s["tier"], pi=s["pi"], known=s["known"],
                               name=s["name"], expected=("plume" if lab["plume"] else "no plume") if lab else "",
                               flux=lab["flux"] if lab else None, sources=lab["sources"] if lab else [],
                               cloud=f["cloud"][i], invalid=f["invalid"][i], **f["feats"].get(i, dict(offset=float("nan"), signal=float("nan"),
                                                                              visible=float("nan"), centre_m=float("nan"),
                                                                              inchip=float("nan"), water=float("nan")))))
    lab_sc = [x for x in scenes if x["expected"]]
    print(f"{len(scenes)} usable scenes, {len(lab_sc)} with a reference answer "
          f"({sum(x['expected'] == 'plume' for x in lab_sc)} plume)")

    # ── calibration ───────────────────────────────────────────────────────────
    # usable for calibration: no scene-wide shift in the Methane layer, little water, features known
    # (scenes whose only reference is a Carbon Mapper plume are soft references: never calibration)
    elig = [x for x in lab_sc if np.isfinite(x["offset"]) and abs(x["offset"]) <= args.max_offset
            and x["water"] <= 0.05 and x["invalid"] <= 0.02 and set(x["sources"]) != {"carbonmapper"}]
    vis = [x["visible"] for x in elig if x["expected"] == "plume" and np.isfinite(x["visible"]) and x["cloud"] < 0.1]
    v_lo, v_hi = np.percentile(vis, [33, 67])
    print(f"MARS plumes with an outline: {len(vis)}; visibility >= {args.vis_moderate}: "
          f"{sum(v >= args.vis_moderate for v in vis)}, >= {args.vis_obvious}: {sum(v >= args.vis_obvious for v in vis)}")
    sig = [x["signal"] for x in elig if x["expected"] == "no plume" and x["cloud"] < 0.1]
    s_lo, s_hi, s_amb = np.percentile(sig, [33, 67, 99])
    print(f"plume visibility terciles {v_lo:.2f} / {v_hi:.2f}; no-plume signal terciles {s_lo:.2f} / {s_hi:.2f}, "
          f"99th pct {s_amb:.2f}")

    def cls(x):
        p, c = x["expected"] == "plume", x["cloud"]
        if 0.15 <= c <= 0.5:
            if p and not (np.isfinite(x["visible"]) and x["visible"] >= args.vis_subtle):
                return None             # a cloudy plume must still show in our layer
            return "cloudy plume" if p else "cloudy no plume"
        if c > 0.1:
            return None
        if p:
            if x["instr"] == "landsat_45":
                return "Landsat 4/5 plume"
            if np.isfinite(x["visible"]):
                if not (x["centre_m"] <= 600 and x["inchip"] >= 0.9):
                    return None         # plume away from the source at the chip centre, or off the chip
                v = x["visible"]
                return ("obvious plume" if v >= args.vis_obvious and c < 0.05 else
                        "moderate plume" if v >= args.vis_moderate else
                        "subtle plume" if v >= args.vis_subtle else None)
            return "rate unknown plume" if x["flux"] is None else None
        if x["signal"] <= s_lo and c < 0.05:
            return "clean no plume"
        if s_lo < x["signal"] <= s_hi:
            return "no plume, some signal"
        return None

    for x in elig:
        x["class"] = cls(x)
    # ambiguous: analyst-checked no plume with a strong local signal (top 1 % of no-plume scenes)
    amb = sorted((x for x in elig if x["expected"] == "no plume" and x["cloud"] < 0.05
                  and "mars" in x["sources"] and x["signal"] >= s_amb), key=lambda x: -x["signal"])
    plan = [("easy", ["obvious plume", "clean no plume"], [8, 8]),
            ("medium", ["moderate plume", "rate unknown plume", "no plume, some signal"], [6, 4, 6]),
            ("hard", ["subtle plume", "Landsat 4/5 plume", "cloudy plume", "cloudy no plume"], [6, 3, 3, 3])]
    used_sites, cal, used_imgs = set(), [], []

    def same_image(x):      # same sensor and date within 10 km: the same plume / image seen twice
        return any(y["instr"] == x["instr"] and y["date"] == x["date"] and km(y["lat"], y["lon"], x["lat"], x["lon"]) < 10
                   for y in used_imgs)

    def take(pool, k, best_first=False):
        groups = defaultdict(list)       # PI / tier 1 / 2 / 6, then countries within
        for x in pool:
            groups["PI" if x["pi"] else f"T{x['tier']}"].append(x)
        for g in groups.values():
            rng.shuffle(g)
            if best_first:               # obvious plumes: the most visible first
                g.sort(key=lambda x: -x["visible"])
            else:
                g.sort(key=lambda x: Counter(y["country"] for y in cal).get(x["country"], 0))
        out = []
        while len(out) < k and any(groups.values()):
            for g in sorted(groups):
                while groups[g]:
                    x = groups[g].pop(0)
                    if x["site"] not in used_sites and not same_image(x):
                        out.append(x)
                        used_sites.add(x["site"])
                        used_imgs.append(x)
                        break
                if len(out) >= k:
                    break
        return out

    blocks = []
    for level, names, ks in plan:
        picked = {n: take([x for x in elig if x["class"] == n], k, best_first=(n == "obvious plume"))
                  for n, k in zip(names, ks)}
        seq = []                                    # alternate classes inside a level
        while any(picked.values()):
            for n in names:
                if picked[n]:
                    x = picked[n].pop(0)
                    x["level"] = level
                    seq.append(x)
        blocks.append(seq)
    ambiguous = []
    for x in amb:
        if x["site"] not in used_sites and not same_image(x):
            used_imgs.append(x)
            x["class"], x["level"] = "ambiguous", "hard"
            ambiguous.append(x)
            used_sites.add(x["site"])
            if len(ambiguous) == 2:
                break
    hard = blocks[2]
    hard[len(hard) // 2:len(hard) // 2] = ambiguous[:1]       # one ambiguous mid-way through the hard block
    hard += ambiguous[1:]
    cal = (blocks[0] + blocks[1] + hard)[:args.n_cal]
    if args.keep_calibration:       # keep an earlier calibration list as it is
        by_key = {(str(x["path"]), x["acq"]): x for x in scenes}
        cal = []
        with open(args.keep_calibration) as fh:
            for r in csv.DictReader(fh):
                x = by_key.get((r["path"], int(r["acq"])))
                if x is None:
                    raise SystemExit(f"--keep-calibration: scene not found: {r['path']} acq {r['acq']}")
                if x["expected"] != r["expected"]:
                    print(f"  [warn] kept calibration scene's reference answer changed: {r['instr']} {r['date']} "
                          f"{r['expected']!r} -> {x['expected']!r}")
                x["class"], x["level"] = r["class"], r["level"]
                cal.append(x)
        print(f"calibration kept from {args.keep_calibration}: {len(cal)} scenes")
    cal_keys = {(x["instr"], x["site"], x["date"]) for x in cal}

    # ── main list ─────────────────────────────────────────────────────────────
    pool = [x for x in lab_sc if x["known"] and (x["instr"], x["site"], x["date"]) not in cal_keys]
    by_site = defaultdict(list)
    for x in pool:
        by_site[(x["site"], x["instr"])].append(x)
    capped = []
    for v in by_site.values():
        v.sort(key=lambda x: x["date"])
        pl = [x for x in v if x["expected"] == "plume"]
        no = [x for x in v if x["expected"] == "no plume"]
        k_p = min(len(pl), max(args.per_site // 2, args.per_site - len(no)))
        capped += b2.spread(pl, k_p) + b2.spread(no, args.per_site - k_p)
    by_c = defaultdict(list)
    for x in capped:
        by_c[x["country"]].append(x)
    avail = {c: len(v) for c, v in by_c.items()}
    cap = max(avail.values())
    while cap > 1 and cap > args.max_country_frac * sum(min(a, cap) for a in avail.values()):
        cap -= 1
    main_list = []
    for c, v in by_c.items():
        if len(v) > cap:            # spread the kept scenes over the country's sites
            per = defaultdict(list)
            for x in v:
                per[x["site"]].append(x)
            for p in per.values():
                rng.shuffle(p)
            v, groups = [], list(per.values())
            rng.shuffle(groups)
            while len(v) < cap:
                for g in groups:
                    if g and len(v) < cap:
                        v.append(g.pop())
        main_list += v
    # PI sites with no dated reference label (the PI's TBD sites, basin points with no cited emitter):
    # their scenes are labelled too, outside the country cap, never in calibration
    pi_unl = defaultdict(list)
    labelled_pi_sites = {x["site"] for x in lab_sc if x["pi"]}
    for x in scenes:
        if x["pi"] and x["site"] not in labelled_pi_sites and (x["instr"], x["site"], x["date"]) not in cal_keys:
            pi_unl[(x["site"], x["instr"])].append(x)
    pi_extra = []
    for v in pi_unl.values():
        pi_extra += b2.spread(sorted(v, key=lambda x: x["date"]), args.per_site)
    print(f"PI sites with no dated labels: {len({k[0] for k in pi_unl})} sites, {len(pi_extra)} scenes added "
          f"to the main list")
    main_list += pi_extra
    rng.shuffle(main_list)

    # ── HOLD ──────────────────────────────────────────────────────────────────
    hold = []
    unl = defaultdict(list)
    for x in scenes:
        if not x["expected"] and x["known"] and x["cloud"] <= 0.1:
            unl[(x["site"], x["instr"])].append(x)
    for v in unl.values():
        hold += b2.spread(sorted(v, key=lambda x: x["date"]), args.hold_per_site)

    # ── write ─────────────────────────────────────────────────────────────────
    used = {x["path"] for x in cal + main_list + hold}
    dep = args.deploy
    for old in dep.glob("*/*"):          # drop links the lists no longer use (only symlinks are touched)
        if old.is_symlink() and old.resolve() not in {p.resolve() for p in used}:
            old.unlink()
    for f in chosen:
        if f["path"] in used:
            dst = dep / f["instr"] / f["path"].name
            dst.parent.mkdir(parents=True, exist_ok=True)
            if dst.is_symlink() or dst.exists():
                if dst.resolve() != f["path"].resolve():
                    raise SystemExit(f"{dst} exists and points elsewhere")
                continue
            dst.symlink_to(f["path"].resolve())
    args.out.mkdir(parents=True, exist_ok=True)

    def line(x, extra=""):
        exp = x["expected"] or "-"
        ref = "; ".join(x["sources"]) + (f" {x['flux']} kg/h" if x["flux"] else "")
        return (f"{x['instr']:<12s} {x['lat']:9.4f} {x['lon']:9.4f} {x['acq']:5d}    # {x['date']} | {exp} | "
                f"{ref or 'no reference label'}{extra}")

    head = [f"# acq_idx refers to the files in {dep}", "# instrument  clat  clon  acq_idx  # date | expected | reference"]
    cl = ["# Calibration list (data_processing/build_lists.py): shown to every labeller first, easy to hard.",
          f"# {len(cal)} scenes, one per site; answers from reference labels in the 4 x 4 km chip."] + head
    lvl = None
    for x in cal:
        if x["level"] != lvl:
            cl += ["", f"# ── {x['level']} ──"]
            lvl = x["level"]
        site = (f"PI site: {x['pi'][:60]}" if x["pi"] else f"tier {x['tier']}") + f"; {x['name'][:50]}; {x['country']}"
        vis = f"plume contrast {x['visible']:.1f}" if np.isfinite(x["visible"]) else f"signal {x['signal']:.1f}"
        cl.append(line(x, f" | {x['class']}; cloud {x['cloud']:.0%}; {vis} | {site}"))
    (args.out / "calibration.txt").write_text("\n".join(cl) + "\n")
    ml = ["# Main labelling list (data_processing/build_lists.py): labelled scenes at known emitter sites,",
          f"# shuffled; {len(main_list)} scenes, no country above {args.max_country_frac:.0%}; plus "
          f"{len(pi_extra)} scenes at the PI's sites with no dated reference label (outside the cap)."] + head + [""]
    ml += [line(x, f" | {x['country']}") for x in main_list]
    (args.out / "labelling.txt").write_text("\n".join(ml) + "\n")
    hl = ["# HOLD (data_processing/build_lists.py): unlabelled clear scenes at known emitter sites; not served."] + head + [""]
    hl += [line(x, f" | {x['country']}") for x in hold]
    (args.out / "hold.txt").write_text("\n".join(hl) + "\n")
    fields = ["instr", "lat", "lon", "acq", "date", "expected", "flux", "sources", "cloud", "offset", "signal",
              "visible", "centre_m", "inchip", "water", "site", "tier",
              "pi", "country", "sector", "name", "class", "level", "path"]
    for name, rows in (("calibration", cal), ("labelling", main_list), ("hold", hold)):
        with open(args.out / f"{name}.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            for x in rows:
                w.writerow(dict(x, sources=";".join(x["sources"]), path=str(x["path"])))
    # the pool the main list and calibration draw from, with where each scene went
    where = {id(x): n for n, rows in (("calibration", cal), ("labelling", main_list)) for x in rows}
    pool_all = [x for x in lab_sc if x["known"]] + [x for v in pi_unl.values() for x in v]
    pool_all += [x for x in cal if not x["known"]]
    with open(args.out / "pool.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields + ["list"], extrasaction="ignore")
        w.writeheader()
        for x in {id(x): x for x in pool_all}.values():
            w.writerow(dict(x, sources=";".join(x["sources"]), path=str(x["path"]), list=where.get(id(x), "")))

    print(f"\ncalibration: {len(cal)} scenes; " + ", ".join(f"{k} {v}" for k, v in Counter(x["class"] for x in cal).items()))
    print("  groups:", dict(Counter("PI" if x["pi"] else f"T{x['tier']}" for x in cal)),
          "| countries:", len({x["country"] for x in cal}), "| sensors:", dict(Counter(x["instr"] for x in cal)))
    print(f"main list: {len(main_list)} scenes at {len({x['site'] for x in main_list})} sites, "
          f"{sum(x['expected'] == 'plume' for x in main_list)} plume; country cap {cap} scenes")
    for c, n in Counter(x["country"] for x in main_list).most_common():
        print(f"  {n:5d}  {c}")
    print(f"HOLD: {len(hold)} scenes | deploy: {len(used)} files linked in {dep}")


if __name__ == "__main__":
    main()
