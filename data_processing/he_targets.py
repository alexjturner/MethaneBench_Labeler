#!/usr/bin/env python
"""
Build a Landsat 4/5 labeling target list from the He et al. 2024 detections
(deep-learning detections over Turkmenistan, each checked by hand in a GUI):

    He, Boyd, Varon & Turner 2024, PNAS 121, e2314600121, "Increased methane
    emissions from oil and gas following the Soviet Union's collapse".
    Data: doi:10.5061/dryad.4mw6m90hp, L5_detections.csv
    (Longitude, Latitude, Datetime MM/DD/YYYY, Q and dQ in kg/h).

Detections closer than --merge-km are grouped into one chip site, anchored on
the coordinate with most detections. For each site, targets come from a single
year (the year with most detections) so gee_fetch pulls one year of background:
up to --k-plume detection dates, spread through that year.

The file lists plumes only. A Landsat 5 date with no listed detection is not a
reliable no-plume label (the model may have missed it), so no no-plume targets
are written. Detections with no flux are kept but are not tiered by
select_calibration.py.

Output (calibration list format, acq_idx -1, read by gee_fetch.py):

    <out>/he_targets.txt

Usage:
    pixi run python data_processing/he_targets.py L5_detections.csv --out he_targets
    pixi run python data_processing/gee_fetch.py --calibration he_targets/he_targets.txt --all --out imagery_he
"""

import argparse, csv, math
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path


def km(a, b):
    return math.hypot((a[0] - b[0]) * 111.0, (a[1] - b[1]) * 111.0 * math.cos(math.radians(a[0])))


def spread(items: list, k: int) -> list:
    if len(items) <= k:
        return items
    return [items[round(i * (len(items) - 1) / (k - 1))] for i in range(k)] if k > 1 else [items[len(items) // 2]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=Path, help="He et al. 2024 L5_detections.csv")
    ap.add_argument("--out", default="he_targets", type=Path)
    ap.add_argument("--merge-km", default=1.5, type=float, help="group detections closer than this (default: 1.5)")
    ap.add_argument("--k-plume", default=3, type=int, help="detection dates per site (default: 3)")
    args = ap.parse_args()

    dets = []
    with open(args.csv, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            q = r["Q (kg/hr)"].strip()
            dets.append(dict(lat=float(r["Latitude"]), lon=float(r["Longitude"]),
                             date=datetime.strptime(r["Datetime"].strip(), "%m/%d/%Y").date(),
                             q=float(q) if q else None, dq=float(r["dQ"]) if r["dQ"].strip() else None))

    counts = Counter((d["lat"], d["lon"]) for d in dets)
    sites = []
    for (lat, lon), _ in counts.most_common():
        s = next((s for s in sites if km((s["lat"], s["lon"]), (lat, lon)) < args.merge_km), None)
        if s is None:
            sites.append(s := dict(lat=lat, lon=lon, coords=set()))
        s["coords"].add((lat, lon))
    for s in sites:
        s["dets"] = [d for d in dets if (d["lat"], d["lon"]) in s["coords"]]

    lines = ["# He et al. 2024 Landsat 5 labeling targets (written by he_targets.py)",
             "# Source: He, Boyd, Varon & Turner 2024, PNAS 121 e2314600121; doi:10.5061/dryad.4mw6m90hp",
             "# Plumes only (the file lists detections); coordinates as published (0.001 deg)",
             "# instrument  clat  clon  acq_idx(-1)  # date | He reference label", ""]
    n = 0
    for s in sorted(sites, key=lambda s: -len(s["dets"])):
        by_day = {}
        for d in s["dets"]:      # one entry per day; the largest flux if several coordinates
            old = by_day.get(d["date"])
            if old is None or (d["q"] or 0) > (old["q"] or 0):
                by_day[d["date"]] = d
        years = Counter(day.year for day in by_day)
        year = max(years, key=lambda y: (years[y], y))
        days = spread(sorted(day for day in by_day if day.year == year), args.k_plume)
        lines.append(f"# He L5 site {s['lat']:.3f}N {s['lon']:.3f}E (Turkmenistan, Oil and Gas, "
                     f"{len(by_day)} He detections 1986-2011)")
        for day in days:
            d = by_day[day]
            ref = (f"He plume {d['q']:.0f} kg/h (dQ {d['dq']:.0f})" if d["q"] is not None
                   else "He plume (no flux reported)")
            if (d["lat"], d["lon"]) != (s["lat"], s["lon"]):
                ref += f" at {d['lat']:.3f}, {d['lon']:.3f}"
            lines.append(f"landsat_45  {s['lat']:9.4f} {s['lon']:9.4f} {-1:5d}    # {day} | {ref}")
            n += 1
        lines.append("")
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "he_targets.txt").write_text("\n".join(lines) + "\n")
    print(f"{len(dets)} detections, {len(sites)} sites, {n} targets -> {(args.out / 'he_targets.txt').resolve()}")


if __name__ == "__main__":
    main()
