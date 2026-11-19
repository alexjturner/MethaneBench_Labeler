#!/usr/bin/env python
"""
Build a labeling target list from the hand-labelled training scenes of He et
al. 2024 (two labellers marked Sentinel-2 / Landsat scenes, mostly at sites
from the literature, as plume or no plume):

    He, Boyd, Varon & Turner 2024, PNAS 121, e2314600121.
    Data: doi:10.5061/dryad.4mw6m90hp, augmented_labelled_data.tar.gz
    (pos_labeller_{1,2}/ and neg_labeller_{1,2}/, file names
    <Sat>_<lon>Ex<lat>N_<YYYYMMDD>_<HHMMSS>_imgMonID<n>[_tag]__<augment>.npz)

Only the file names are used (sensor, position, date, folder = label); each
scene appears once per augmentation. Scenes labelled plume by one labeller and
no plume by the other are dropped. Landsat 7 has no sensor in the labeler and
is skipped (L5 -> landsat_45, L8 -> landsat_89, S2 -> sentinel2).

Scenes closer than --merge-km are one chip site. For each site and sensor the
targets come from the year with most labelled scenes: up to --k-plume plume and
--k-clear no-plume dates, spread through the year. With --mars, days where
MARS-S2L has the same sensor and day within --mars-km and disagrees are
dropped, and each target says whether MARS agrees. The labels carry no flux.

Output (calibration list format, acq_idx -1, read by gee_fetch.py):

    <out>/he_labels_targets.txt

Usage:
    tar -tzf augmented_labelled_data.tar.gz > augmented_labelled_data_filelist.txt
    pixi run python data_processing/he_labels_targets.py augmented_labelled_data_filelist.txt --out he_labels \\
        --mars validated_images_all.csv
"""

import argparse, csv, math, re
from collections import Counter, defaultdict
from pathlib import Path

PAT = re.compile(r"(pos|neg)_labeller_(\d)/(\w+?)_(-?[\d.]+)Ex(-?[\d.]+)N_(\d{8})_(\d{6})_imgMonID\d+(?:_\w+?)?__\d+\.npz")
SENSOR = {"S2": "sentinel2", "L8": "landsat_89", "L5": "landsat_45"}
MARS_SENSOR = {"S2A": "sentinel2", "S2B": "sentinel2", "S2C": "sentinel2", "LC08": "landsat_89", "LC09": "landsat_89"}
# Rough country boxes for the sites in this set: (name, lat0, lat1, lon0, lon1)
COUNTRIES = [("Turkmenistan", 35, 43, 52, 67), ("Algeria", 19, 37.5, -9, 12), ("United States of America", 24, 50, -125, -66),
             ("Russian Federation", 56, 75, 30, 180)]


def country(lat: float, lon: float) -> str:
    return next((c for c, a, b, x, y in COUNTRIES if a <= lat <= b and x <= lon <= y), "other")


def km(a, b):
    return math.hypot((a[0] - b[0]) * 111.0, (a[1] - b[1]) * 111.0 * math.cos(math.radians(a[0])))


def spread(items: list, k: int) -> list:
    if len(items) <= k:
        return items
    return [items[round(i * (len(items) - 1) / (k - 1))] for i in range(k)] if k > 1 else [items[len(items) // 2]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("filelist", type=Path, help="file list of augmented_labelled_data.tar.gz (tar -tzf)")
    ap.add_argument("--out", default="he_labels", type=Path)
    ap.add_argument("--mars", type=Path, help="MARS-S2L validated_images_all.csv, for the agreement check")
    ap.add_argument("--mars-km", default=2.0, type=float)
    ap.add_argument("--merge-km", default=1.5, type=float)
    ap.add_argument("--k-plume", default=3, type=int)
    ap.add_argument("--k-clear", default=3, type=int)
    args = ap.parse_args()

    labs = defaultdict(set)     # (sensor, lat, lon, date) -> {"pos", "neg"}
    for line in args.filelist.read_text().splitlines():
        m = PAT.search(line)
        if m and m[3] in SENSOR:
            d = f"{m[6][:4]}-{m[6][4:6]}-{m[6][6:]}"
            labs[(SENSOR[m[3]], float(m[5]), float(m[4]), d)].add(m[1])
    n_conf = sum(len(v) > 1 for v in labs.values())
    scenes = {k: v.pop() == "pos" for k, v in labs.items() if len(v) == 1}

    counts = Counter((k[1], k[2]) for k in scenes)
    sites = []
    for p, _ in counts.most_common():
        s = next((s for s in sites if km((s["lat"], s["lon"]), p) < args.merge_km), None)
        if s is None:
            sites.append(s := dict(lat=p[0], lon=p[1], coords=set()))
        s["coords"].add(p)

    mars = defaultdict(dict)    # site index -> (sensor, day) -> plume?
    if args.mars:
        csv.field_size_limit(10 ** 9)
        with open(args.mars) as f:
            for r in csv.DictReader(f):
                if r["satellite"] not in MARS_SENSOR or r["observability"] != "clear":
                    continue
                p = (float(r["lat"]), float(r["lon"]))
                for i, s in enumerate(sites):
                    if km((s["lat"], s["lon"]), p) < args.mars_km:
                        key = (MARS_SENSOR[r["satellite"]], r["tile_date"][:10])
                        mars[i][key] = mars[i].get(key, False) or r["isplume"] == "True"

    lines = ["# He et al. 2024 hand-labelled scenes as labeling targets (written by he_labels_targets.py)",
             "# Source: He, Boyd, Varon & Turner 2024, PNAS 121 e2314600121; doi:10.5061/dryad.4mw6m90hp",
             "# instrument  clat  clon  acq_idx(-1)  # date | He labeller reference label", ""]
    agree_tot, n = Counter(), Counter()
    for i, s in enumerate(sites):
        mine = {(k[0], k[3]): v for k, v in scenes.items() if (k[1], k[2]) in s["coords"]}
        agree = {}
        for key, v in mine.items():
            if key in mars[i]:
                agree[key] = "MARS agrees" if mars[i][key] == v else "MARS disagrees"
                agree_tot[("plume" if v else "no plume", "plume" if mars[i][key] else "no plume")] += 1
            else:
                agree[key] = "not in MARS"
        mine = {k: v for k, v in mine.items() if agree[k] != "MARS disagrees"}
        if not mine:
            continue
        c = country(s["lat"], s["lon"])
        lines.append(f"# HeLab site {s['lat']:.3f}N {s['lon']:.3f}E ({c}, Oil and Gas, "
                     f"{sum(mine.values())} He plume scenes)" + ("" if any(mine.values()) else " negative example"))
        for sensor in ("sentinel2", "landsat_89", "landsat_45"):
            days = {d: v for (sn, d), v in mine.items() if sn == sensor}
            if not days:
                continue
            years = Counter(d[:4] for d in days)
            year = max(years, key=lambda y: (sum(days[d] for d in days if d.startswith(y)), years[y], y))
            plume = spread(sorted(d for d, v in days.items() if v and d.startswith(year)), args.k_plume)
            clear = spread(sorted(d for d, v in days.items() if not v and d.startswith(year)), args.k_clear)
            for d in sorted(plume + clear):
                lab = "plume" if days[d] else "no plume"
                lines.append(f"{sensor:11s} {s['lat']:9.4f} {s['lon']:9.4f} {-1:5d}    # {d} | "
                             f"He labeller {lab} ({agree[(sensor, d)]})")
                n[lab] += 1
        lines.append("")
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "he_labels_targets.txt").write_text("\n".join(lines) + "\n")
    print(f"{len(scenes)} usable scenes ({n_conf} with conflicting labels dropped), {len(sites)} sites")
    if args.mars:
        print("vs MARS on shared sensor-days: " + ", ".join(
            f"He {a} / MARS {b}: {agree_tot[(a, b)]}" for a in ("plume", "no plume") for b in ("plume", "no plume")))
    print(f"targets {dict(n)} -> {(args.out / 'he_labels_targets.txt').resolve()}")


if __name__ == "__main__":
    main()
