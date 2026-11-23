#!/usr/bin/env python
"""
Build a labeling target list for the Stanford controlled-release sites from
the MARS-S2L labels (UNEP IMEO analysts checked each Sentinel-2 / Landsat 8/9
image as plume or no plume). MARS lists these sites with split "Not Used", so
mars_targets.py leaves them out.

    Ehrenberg, AZ 2021   Sherwin et al. 2023, Sci Rep 13:3836 (16 Oct - 3 Nov 2021)
    Casa Grande, AZ      Stanford 2022 and 2024 campaigns
    CNT_REL_P0_2024      41.28 N, 110.93 W; MARS has no plumes here

For each site, sensor and campaign year the targets are:

    plume       every clear MARS plume date (MARS flux in the comment)
    in window   clear MARS no-plume dates inside the campaign window. Release
                may have been off or below detection: kept for scoring against
                metered rates later, flagged so select_calibration.py does not
                use them as no-plume answers
    no release  --k-clear clear MARS no-plume dates in the same year, at least
                --gap-days from the campaign window (same year, so gee_fetch
                pulls no extra background)

Campaign windows: the published window where known (CAMPAIGNS below), else the
MARS plume dates +/- --pad-days. With --sherwin, Ehrenberg 2021 plume dates
carry the metered release rate at the overpass (Sherwin et al. 2023 data,
github.com/JSRuthe/Controlled_Release_2021 matchedDF_Satellites_*.csv),
which select_calibration.py then uses as the flux. With --sherwin2022, Casa
Grande 2022 dates carry the metered rate at the overpass (Sherwin et al. 2024,
AMT 17:765, Oct - Nov 2022 campaign; zenodo.org/doi/10.5281/zenodo.10149991,
Satellite_overpasses_with_release_rates_20230404.csv, CH4 kg/h over the 5 min
before the overpass):

    MARS plume                  metered rate replaces the MARS flux estimate
    MARS no plume, in window    metered <= --no-release-kgh: release off (or
                                negligible) at the overpass, used as no plume;
                                metered above it: kept flagged "in release
                                window" (MARS saw no plume although gas was
                                released), not used as an answer
Casa Grande 2024 keeps the MARS flux estimate (no metered rates in hand). The
target dates themselves do not change, so no re-pull is needed.

Output (calibration list format, acq_idx -1, read by gee_fetch.py):

    <out>/release_targets.txt

Usage:
    pixi run python data_processing/release_targets.py validated_images_all.csv --out release_targets \
        --sherwin matchedDF_Satellites_230118c.csv --sherwin2022 Satellite_overpasses_with_release_rates_20230404.csv
    pixi run python data_processing/gee_fetch.py --calibration release_targets/release_targets.txt --all --out imagery_releases
"""

import argparse, csv, random
from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path

SENSOR = {"S2A": "sentinel2", "S2B": "sentinel2", "S2C": "sentinel2", "LC08": "landsat_89", "LC09": "landsat_89"}
NAMES = {"Standford_controlled_releases_2021": "Ehrenberg AZ 2021 releases",
         "Standford_controlled_releases": "Casa Grande AZ releases",
         "CNT_REL_P0_2024": "2024 release site CNT_REL_P0_2024"}
# Published campaign windows, (site, year) -> (first, last day)
CAMPAIGNS = {("Standford_controlled_releases_2021", 2021): (date(2021, 10, 16), date(2021, 11, 3), "Sherwin et al. 2023")}


def load_metered(path: Path) -> dict:
    """(sensor, day) -> metered CH4 release rate (kg/h, 60 s mean at the overpass), averaged over teams."""
    sat = {"Sentinel-2": "sentinel2", "Landsat 8": "landsat_89"}
    vals = defaultdict(list)
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["Satellite"] in sat and r["cr_kgh_CH4_mean60"]:
                vals[(sat[r["Satellite"]], d(r["Stanford_timestamp"]))].append(float(r["cr_kgh_CH4_mean60"]))
    return {k: sum(v) / len(v) for k, v in vals.items()}


def load_metered_2022(path: Path) -> dict:
    """(sensor, day) -> metered CH4 release rate (kg/h) at the overpass, Casa Grande 2022."""
    sat = {"Sentinel-2": "sentinel2", "LandSat": "landsat_89"}
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["Satellite"] in sat and r["ch4_kgh_mean"].strip():
                out[(sat[r["Satellite"]], date.fromisoformat(r["Date"]))] = float(r["ch4_kgh_mean"])
    return out


def d(s: str) -> date:
    return date.fromisoformat(s[:10])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=Path, help="MARS-S2L validated_images_all.csv")
    ap.add_argument("--out", default="release_targets", type=Path)
    ap.add_argument("--k-clear", default=4, type=int, help="no-release dates per site, sensor and year (default: 4)")
    ap.add_argument("--pad-days", default=14, type=int, help="window padding around MARS plume dates (default: 14)")
    ap.add_argument("--gap-days", default=30, type=int, help="no-release dates at least this far from the window")
    ap.add_argument("--null-year", default=2024, type=int, help="year to use at the site with no MARS plumes")
    ap.add_argument("--sherwin", type=Path,
                    help="Sherwin et al. 2023 matchedDF_Satellites_*.csv: metered rates for Ehrenberg 2021")
    ap.add_argument("--sherwin2022", type=Path,
                    help="Sherwin et al. 2024 Satellite_overpasses_with_release_rates_*.csv: Casa Grande 2022 rates")
    ap.add_argument("--no-release-kgh", default=10.0, type=float,
                    help="in-window dates with a metered rate at or below this are no-plume answers (default 10)")
    ap.add_argument("--seed", default=0, type=int)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    metered = load_metered(args.sherwin) if args.sherwin else {}
    metered22 = load_metered_2022(args.sherwin2022) if args.sherwin2022 else {}

    csv.field_size_limit(10 ** 9)
    sites = defaultdict(list)
    with open(args.csv) as f:
        for r in csv.DictReader(f):
            if r["sector"] == "Controlled Releases" and r["satellite"] in SENSOR and r["observability"] == "clear":
                sites[r["location_name"]].append(r)

    lines = ["# Controlled-release labeling targets from MARS-S2L (written by release_targets.py)",
             "# Source: Mateo-Garcia et al. 2025, arXiv:2511.21777; huggingface.co/datasets/UNEP-IMEO/MARS-S2L",
             "# instrument  clat  clon  acq_idx(-1)  # date | MARS reference label", ""]
    n = defaultdict(int)
    for name, rows in sorted(sites.items()):
        lat, lon = float(rows[0]["lat"]), float(rows[0]["lon"])
        imgs = {}   # (sensor, day) -> flux or None; a plume in either S2A/B counts
        for r in rows:
            key = (SENSOR[r["satellite"]], d(r["tile_date"]))
            flux = float(r["ch4_fluxrate"] or 0) if r["isplume"] == "True" else None
            imgs[key] = flux if imgs.get(key) is None else max(imgs[key], flux or 0)
        plume_days = sorted(day for (_, day), f in imgs.items() if f is not None)
        years = sorted({day.year for day in plume_days}) or [args.null_year]
        windows = {}
        for y in years:
            if (name, y) in CAMPAIGNS:
                windows[y] = CAMPAIGNS[(name, y)]
            elif any(day.year == y for day in plume_days):
                ds = [day for day in plume_days if day.year == y]
                windows[y] = (ds[0] - timedelta(args.pad_days), ds[-1] + timedelta(args.pad_days),
                              f"MARS plume dates +/- {args.pad_days} d")
            else:
                windows[y] = None   # no plumes, campaign dates unknown

        lines.append(f"# MARS {NAMES.get(name, name)} ({rows[0]['country']}, Controlled Releases, "
                     f"{len(plume_days)} MARS plumes)" + ("" if plume_days else " negative example"))
        for sensor in ("sentinel2", "landsat_89"):
            for y in years:
                w = windows[y]
                days = sorted(day for (sn, day) in imgs if sn == sensor and day.year == y)
                out = []
                for day in days:
                    f = imgs[(sensor, day)]
                    inside = w and w[0] <= day <= w[1]
                    m, ref = None, ""
                    if name == "Standford_controlled_releases_2021":
                        m, ref = metered.get((sensor, day)), "Sherwin et al. 2023, 60 s mean"
                    elif name == "Standford_controlled_releases" and day.year == 2022:
                        m, ref = metered22.get((sensor, day)), "Sherwin et al. 2024, 5 min mean"
                    if f is not None and m is not None:
                        out.append((day, f"metered plume {m:.0f} kg/h ({ref}); "
                                         f"MARS plume {f:.0f} kg/h | release campaign ({w[2]})"))
                    elif f is not None:
                        out.append((day, f"MARS plume {f:.0f} kg/h | release campaign ({w[2]})"))
                    elif inside and m is not None and m <= args.no_release_kgh:
                        out.append((day, f"MARS no plume; metered release {m:.1f} kg/h at the overpass ({ref}) "
                                         f"| release off during campaign ({w[2]})"))
                    elif inside and m is not None:
                        out.append((day, f"MARS no plume | in release window ({w[2]}); metered {m:.0f} kg/h "
                                         f"({ref}) but MARS saw no plume"))
                    elif inside:
                        out.append((day, f"MARS no plume | in release window ({w[2]}); release rate unknown"))
                far = [day for day in days if imgs[(sensor, day)] is None
                       and (w is None or day < w[0] - timedelta(args.gap_days) or day > w[1] + timedelta(args.gap_days))]
                for day in rng.sample(far, min(args.k_clear, len(far))):
                    out.append((day, "MARS no plume | outside release window" if w else
                                "MARS no plume | release site, no MARS plumes, campaign dates unknown"))
                for day, note in sorted(out):
                    lines.append(f"{sensor:11s} {lat:9.4f} {lon:9.4f} {-1:5d}    # {day} | {note}")
                    n["plume" if "plume" in note.split(" |")[0] and "no plume" not in note.split(" |")[0] else "in window" if "in release window" in note else "release off" if "release off" in note else "no release"] += 1
        lines.append("")
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "release_targets.txt").write_text("\n".join(lines) + "\n")
    print(f"{len(sites)} sites; targets: {dict(n)} -> {(args.out / 'release_targets.txt').resolve()}")


if __name__ == "__main__":
    main()
