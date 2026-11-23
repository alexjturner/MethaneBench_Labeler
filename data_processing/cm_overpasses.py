#!/usr/bin/env python
"""
Same-day Sentinel-2 / Landsat 8-9 overpasses for Carbon Mapper plumes in MethaneS2CM, and a
labelling target list from them.

Inputs
    $DATA/methanes2cm/meta/*/*.csv                   MethaneS2CM split CSVs (HF H1deaki/MethaneS2CM;
                                                     Liu et al. 2025, KDD; CC BY-NC 4.0): position,
                                                     Carbon Mapper rate and label, but no date
    $DATA/carbonmapper_catalog/plume_catalog_*.csv   Carbon Mapper public plume catalogue
                                                     (api.carbonmapper.org/api/v1/catalog/plume-csv)
    --match writes $DATA/methanes2cm/meta/plumes_with_dates.csv: each distinct MethaneS2CM plume
    (label 1; position + rate) matched to the CH4 catalogue plume at the same position (< 1e-4 deg),
    the closest rate when several; this gives its date, platform, plume id, country and sector.
    lists/{calibration,labelling,hold}.csv           sites we already have (for the "new site" flag)

For each plume >= --min-kgh this queries Earth Engine image metadata only (no pixels): every
Sentinel-2 L1C and Landsat 8/9 Tier 1 TOA image over the plume point on the plume's UTC day, with
its tile cloud cover and the time between the Carbon Mapper detection and the overpass.

Outputs (in --out)
    overpasses.csv           one row per plume and sensor with a same-day image
    methanes2cm_targets.txt  target list (calibration format, acq_idx -1) for gee_fetch.py: one
                             entry per site (plumes within 1 km), sensor and plume day with a
                             same-day image of tile cloud <= --max-tile-cloud. The label is
                             "CM plume <kg/h> kg/h": Carbon Mapper saw a plume that day, which may
                             be too small or too far in time from the overpass to show in the
                             image, so it is a soft reference (main list only, never calibration)

Usage:
    pixi run python data_processing/cm_overpasses.py --match
    pixi run python data_processing/gee_fetch.py --calibration $DATA/methanes2cm/targets/methanes2cm_targets.txt \\
        --all --out $DATA/methanes2cm/imagery
"""

import argparse, csv, math, sys
from collections import defaultdict
from datetime import datetime, timedelta, timezone
from pathlib import Path

import ee

DATA = Path("/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies")
REPO = Path(__file__).resolve().parent.parent
COLLECTIONS = {
    "sentinel2": (["COPERNICUS/S2_HARMONIZED"], "CLOUDY_PIXEL_PERCENTAGE"),
    "landsat_89": (["LANDSAT/LC08/C02/T1_TOA", "LANDSAT/LC09/C02/T1_TOA"], "CLOUD_COVER"),
}


def km(a_lat, a_lon, b_lat, b_lon):
    return math.hypot((a_lat - b_lat) * 111.0, (a_lon - b_lon) * 111.0 * math.cos(math.radians(a_lat)))


def match_catalog(meta: Path, catalog: Path, out: Path):
    """MethaneS2CM plumes (label 1) -> Carbon Mapper catalogue entries (date, platform, ...)."""
    seen, plumes = set(), []
    for f in sorted(meta.glob("*/*.csv")):
        for r in csv.DictReader(open(f)):
            k = (r["latitude"], r["longitude"], r["emission_auto"])
            if r["label"] == "1" and k not in seen:
                seen.add(k)
                plumes.append(r)
    buckets = defaultdict(list)
    with open(catalog) as f:
        for r in csv.DictReader(f):
            if r["gas"] == "CH4":
                lat, lon = float(r["plume_latitude"]), float(r["plume_longitude"])
                buckets[(math.floor(lat * 1000), math.floor(lon * 1000))].append((lat, lon, r))
    rows = []
    for p in plumes:
        lat, lon = float(p["latitude"]), float(p["longitude"])
        em = float(p["emission_auto"]) if p["emission_auto"] else None
        bi, bj = math.floor(lat * 1000), math.floor(lon * 1000)
        cands = [r for i in (-1, 0, 1) for j in (-1, 0, 1) for a, b, r in buckets.get((bi + i, bj + j), [])
                 if abs(a - lat) < 1e-4 and abs(b - lon) < 1e-4]
        if not cands:
            continue
        c = min(cands, key=lambda r: abs(float(r["emission_auto"] or -1) - em) if em is not None else 0)
        rows.append(dict(latitude=lat, longitude=lon, emission_auto=p["emission_auto"],
                         emission_uncertainty_auto=p["emission_uncertainty_auto"], datetime=c["datetime"],
                         platform=c["platform"], cm_emission=c["emission_auto"], country=c["country"],
                         sector=c["ipcc_sector"], plume_id=c["plume_id"]))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"MethaneS2CM: {len(plumes)} distinct plumes, {len(rows)} matched to the catalogue -> {out}")


def same_day_images(plumes: list, instr: str) -> dict:
    """plume index -> [(UTC datetime, tile cloud %)] for one sensor, one batched request per chunk."""
    ids, cloud_prop = COLLECTIONS[instr]
    col = ee.ImageCollection(ids[0])
    for c in ids[1:]:
        col = col.merge(ee.ImageCollection(c))
    out = {}
    for start in range(0, len(plumes), 150):
        chunk = plumes[start:start + 150]
        fc = ee.FeatureCollection([
            ee.Feature(ee.Geometry.Point([p["lon"], p["lat"]]), {"k": start + j, "day": p["day"]})
            for j, p in enumerate(chunk)])

        def per_plume(f):
            d = ee.Date(f.get("day"))
            hits = col.filterBounds(f.geometry()).filterDate(d, d.advance(1, "day"))
            return f.set("t", hits.aggregate_array("system:time_start"),
                         "c", hits.aggregate_array(cloud_prop))

        for f in fc.map(per_plume).getInfo()["features"]:
            pr = f["properties"]
            out[pr["k"]] = [(datetime.fromtimestamp(t / 1000, tz=timezone.utc), c)
                            for t, c in zip(pr["t"], pr["c"])]
        print(f"  {instr}: {min(start + 150, len(plumes))}/{len(plumes)}", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plumes", type=Path, default=DATA / "methanes2cm/meta/plumes_with_dates.csv")
    ap.add_argument("--out", type=Path, default=DATA / "methanes2cm/targets")
    ap.add_argument("--min-kgh", default=1000.0, type=float, help="smallest Carbon Mapper rate to use (default 1000)")
    ap.add_argument("--max-tile-cloud", default=50.0, type=float,
                    help="skip same-day images with more tile cloud than this %% (default 50)")
    ap.add_argument("--project", default="buyouts-432422")
    ap.add_argument("--match", action="store_true",
                    help="first (re)build --plumes from the MethaneS2CM CSVs and the Carbon Mapper catalogue")
    ap.add_argument("--catalog", type=Path, default=DATA / "carbonmapper_catalog/plume_catalog_20261120.csv")
    args = ap.parse_args()
    if args.match:
        match_catalog(DATA / "methanes2cm/meta", args.catalog, args.plumes)
    ee.Initialize(project=args.project)

    with open(args.plumes) as f:
        rows = [r for r in csv.DictReader(f) if r["emission_auto"] and float(r["emission_auto"]) >= args.min_kgh]
    ours = []
    for n in ("calibration", "labelling", "hold"):
        with open(REPO / "lists" / f"{n}.csv") as f:
            ours += [(float(r["lat"]), float(r["lon"])) for r in csv.DictReader(f)]
    ours = list(set(ours))
    plumes = []
    for r in rows:
        dt = datetime.fromisoformat(r["datetime"].replace("+00", "+00:00"))
        lat, lon = float(r["latitude"]), float(r["longitude"])
        plumes.append(dict(lat=lat, lon=lon, dt=dt, day=dt.strftime("%Y-%m-%d"), kgh=float(r["emission_auto"]),
                           platform=r["platform"], plume_id=r["plume_id"], country=r["country"], sector=r["sector"],
                           new_site=not any(km(lat, lon, a, b) < 2 for a, b in ours)))
    print(f"{len(plumes)} plumes >= {args.min_kgh:.0f} kg/h; {sum(p['new_site'] for p in plumes)} at new sites")

    hits = {instr: same_day_images(plumes, instr) for instr in COLLECTIONS}

    args.out.mkdir(parents=True, exist_ok=True)
    rec = []
    for instr, h in hits.items():
        for k, imgs in h.items():
            if not imgs:
                continue
            p = plumes[k]
            t, c = min(imgs, key=lambda x: abs((x[0] - p["dt"]).total_seconds()))
            rec.append(dict(p, instr=instr, overpass=t.isoformat(timespec="minutes"), tile_cloud=round(c, 1),
                            dt_hours=round((t - p["dt"]).total_seconds() / 3600, 2)))
    fields = ["plume_id", "lat", "lon", "day", "kgh", "platform", "country", "sector", "new_site", "instr",
              "overpass", "tile_cloud", "dt_hours"]
    with open(args.out / "overpasses.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rec)

    # sites: plumes within 1 km, centred on the site's largest plume (plumes taken largest first, then by
    # plume id, so sites do not depend on input order); one target per site, sensor and day
    sites = []
    for p in sorted(plumes, key=lambda p: (-p["kgh"], p["plume_id"])):
        s = next((s for s in sites if km(s["lat"], s["lon"], p["lat"], p["lon"]) < 1), None)
        if s is None:
            sites.append(dict(lat=p["lat"], lon=p["lon"], country=p["country"], sector=p["sector"],
                              new=p["new_site"]))
    best = {}
    for r in rec:
        if r["tile_cloud"] > args.max_tile_cloud:
            continue
        s = next(i for i, s in enumerate(sites) if km(s["lat"], s["lon"], r["lat"], r["lon"]) < 1)
        key = (s, r["instr"], r["day"])
        if key not in best or r["kgh"] > best[key]["kgh"]:
            best[key] = r
    by_site = defaultdict(list)
    for (s, instr, day), r in best.items():
        by_site[s].append((instr, day, r))
    lines = ["# Carbon Mapper plumes (MethaneS2CM, Liu et al. 2025 KDD; Carbon Mapper public catalogue) with a",
             "# same-day Sentinel-2 / Landsat 8-9 image (written by cm_overpasses.py). Soft reference: Carbon",
             "# Mapper saw a plume that day; it may not show in the image (small, or hours from the overpass).",
             "# instrument  clat  clon  acq_idx(-1)  # date | CM reference label", ""]
    for i in sorted(by_site):
        s = sites[i]
        lines.append(f"# Carbon Mapper site {s['lat']:.4f}, {s['lon']:.4f} ({s['country']}, {s['sector']}"
                     + (", new site" if s["new"] else ", near an existing site") + ")")
        for instr, day, r in sorted(by_site[i]):
            lines.append(f"{instr:11s} {s['lat']:9.4f} {s['lon']:9.4f} {-1:5d}    # {day} | CM plume {r['kgh']:.0f} kg/h "
                         f"({r['platform']}, {r['plume_id']}; overpass {r['dt_hours']:+.1f} h, tile cloud "
                         f"{r['tile_cloud']:.0f} %)")
        lines.append("")
    (args.out / "methanes2cm_targets.txt").write_text("\n".join(lines) + "\n")

    n_new = sum(1 for (s, _, _) in best if sites[s]["new"])
    print(f"\nplume-sensor pairs with a same-day image: {len(rec)} "
          f"({sum(r['tile_cloud'] <= args.max_tile_cloud for r in rec)} with tile cloud <= {args.max_tile_cloud:.0f} %)")
    for instr in COLLECTIONS:
        rr = [r for r in rec if r["instr"] == instr and r["tile_cloud"] <= args.max_tile_cloud]
        print(f"  {instr}: {len(rr)} plumes; |dt| <= 1 h: {sum(abs(r['dt_hours']) <= 1 for r in rr)}, "
              f"<= 3 h: {sum(abs(r['dt_hours']) <= 3 for r in rr)}")
    print(f"targets: {len(best)} (site, sensor, day) at {len(by_site)} sites, {n_new} at new sites "
          f"-> {args.out / 'methanes2cm_targets.txt'}")


if __name__ == "__main__":
    main()
