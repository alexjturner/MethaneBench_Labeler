#!/usr/bin/env python
"""
Compile the known methane emitter locations from every reference source we
have gathered into one table, and group them into sites.

Sources (paths relative to --data/existing_studies, one folder per study):

    mars          MARS-S2L, mars_s2l/meta/validated_images_all.csv (one row per MARS
                  location; controlled-release sites included, sector says so)
    he2024_l5     He et al. 2024 Landsat 5 detections, he2024/meta/L5_detections.csv
    he2024_labels He et al. 2024 hand-labelled training scenes (file names in
                  he2024/meta/augmented_labelled_data_filelist.txt)
    irakulis2022  Irakulis-Loitxate et al. 2022 SI Table S2 (29 emitters), with the
                  day counts read from Fig. S7 (irakulis-loitxate2022/targets/irakulis_days.csv)
    ch4net2024    Vaughan et al. 2024 (CH4Net) Table 2: 23 sites, % of 2021 images with a plume
    varon2021     Varon et al. 2021: the two sources in the paper
    guanter2026   Guanter et al. 2026, ACP 26:2941 (MethaneSAT): supplement plume tables,
                  existing_studies/guanter2026/supplement/MethaneSAT_plumes_FigA{1,2}.csv (dated source points)
    schuit2023_tropomi  Schuit et al. 2023, ACP 23:9071: all 2021 TROPOMI plume detections
                  (Zenodo 8087134); TROPOMI pixels are ~5.5 x 7 km, so positions are km-scale
    schuit2023_highres  the 15 GHGSat / PRISMA / Sentinel-2 scenes of the same paper's interactive
                  map (Zenodo 8355808), existing_studies/schuit2023/schuit2023_highres_scenes.csv: scene
                  centre and date; the source lies somewhere in the scene footprint
    naus2023      Naus et al. 2023, ES&T 57:19545, SI Table S4: 11 Sentinel-2 super-emitters in
                  Hassi R'Mel and Hassi Messaoud (2020 plume counts) + the GHGSat inactive flare
                  near M06 (SI Sect. S3); per-day detections are only in Fig. S5
    cusworth2022  Cusworth et al. 2022, PNAS 119:e2202338119: Carbon Mapper airborne plume list
                  2020-2021 (Zenodo 5606120, converted to CSV); one row per source_id
    pi_list       the PI's original calibration list (calibration_scenes.txt): one row per
                  site header, citation as given there

Not included (no usable positions published): Ehret et al. 2022 (flux and country
only), Lauvaux et al. 2022 (TROPOMI plume list only via Kayrros Methane Watch),
Frankenberg et al. 2016 (Four Corners plumes shown in figures only), Gvakharia et
al. 2017 (Bakken flares sampled by aircraft; no coordinates, and flare methane is
far below satellite detection).

Rows closer than --merge-km are grouped into one site (greedy, anchored on the
row with most labelled plume dates).

Outputs (in --out):

    emitter_locations.csv   one row per source location
    emitter_sites.csv       one row per grouped site: position, sources, counts per source

Usage:
    pixi run python data_processing/compile_emitters.py \\
        --out /home/disk/hermes00/hikarim/MethaneBench/data/existing_studies/reference_emitters
"""

import argparse, csv, math, re
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from pathlib import Path

from irakulis_targets import EMITTERS as IRAKULIS

REPO = Path(__file__).resolve().parent.parent

# Vaughan et al. 2024, AMT 17:2583, Table 2: site, lon, lat, % of 2021 images with a plume
CH4NET = """T1 53.6367 39.49687 17.0
T2 53.77274 39.52148 0.0
T3 53.77903 39.52137 0.0
T4 53.74292 39.4739 1.0
T5 53.78836 39.46428 1.0
T6 53.77502 39.4616 38.0
T7 53.77921 39.45965 39.0
T8 53.68117 39.44955 0.0
T9 53.76506 39.36045 23.0
T10 53.83516 39.38584 0.0
T11 53.87509 39.35498 8.0
T12 54.23498 38.85515 15.0
T13 54.20931 38.57959 0.0
T14 54.20049 38.55747 37.0
T15 54.20393 38.51871 0.0
T16 54.19769 38.50798 0.0
T17 54.19764 38.49393 10.0
T18 54.02832 38.33078 16.0
T19 54.03149 38.36017 0.0
T20 53.89857 37.90825 16.0
T21 53.91623 37.9286 1.0
T22 53.92431 37.92913 23.0
T23 53.92702 37.71665 0.0"""

FIELDS = ["source", "source_id", "name", "lat", "lon", "country", "sector", "sensors", "first_date", "last_date",
          "n_plume_dates", "n_noplume_dates", "max_flux_kgh", "notes"]
MARS_SENSOR = {"S2A": "S2", "S2B": "S2", "S2C": "S2", "LC08": "L8/9", "LC09": "L8/9"}
HE_PAT = re.compile(r"(pos|neg)_labeller_\d/(\w+?)_(-?[\d.]+)Ex(-?[\d.]+)N_(\d{8})_")


def km(a, b):
    return math.hypot((a[0] - b[0]) * 111.0, (a[1] - b[1]) * 111.0 * math.cos(math.radians(a[0])))


def row(**kw) -> dict:
    return {f: kw.get(f, "") for f in FIELDS}


def mars(path: Path) -> list:
    csv.field_size_limit(10 ** 9)
    locs = defaultdict(list)
    with open(path) as f:
        for r in csv.DictReader(f):
            locs[r["id_location"]].append(r)
    out = []
    for lid, v in locs.items():
        clear = [r for r in v if r["observability"] == "clear"]
        days = defaultdict(lambda: [False, 0.0])
        for r in clear:
            d = days[r["tile_date"][:10]]
            if r["isplume"] == "True":
                d[0] = True
                d[1] = max(d[1], float(r["ch4_fluxrate"] or 0))
        r0 = v[0]
        dates = sorted(r["tile_date"][:10] for r in v)
        out.append(row(source="mars", source_id=lid, name=r0["location_name"], lat=round(float(r0["lat"]), 5),
                       lon=round(float(r0["lon"]), 5), country=r0["country"], sector=r0["sector"],
                       sensors="/".join(sorted({MARS_SENSOR.get(r["satellite"], r["satellite"]) for r in v})),
                       first_date=dates[0], last_date=dates[-1],
                       n_plume_dates=sum(p for p, _ in days.values()),
                       n_noplume_dates=sum(not p for p, _ in days.values()),
                       max_flux_kgh=round(max((q for _, q in days.values()), default=0)) or "",
                       notes=f"offshore={r0['offshore']}; split={r0['split_name']}; case_study={r0['case_study']}"))
    return out


def he_l5(path: Path) -> list:
    by = defaultdict(list)
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            by[(float(r["Latitude"]), float(r["Longitude"]))].append(r)
    out = []
    for (lat, lon), v in by.items():
        dates = sorted(datetime.strptime(r["Datetime"].strip(), "%m/%d/%Y").date().isoformat() for r in v)
        q = [float(r["Q (kg/hr)"]) for r in v if r["Q (kg/hr)"].strip()]
        out.append(row(source="he2024_l5", source_id=f"{lat:.3f}_{lon:.3f}", name="", lat=lat, lon=lon,
                       country="Turkmenistan", sector="Oil and Gas", sensors="L5", first_date=dates[0],
                       last_date=dates[-1], n_plume_dates=len(set(dates)), n_noplume_dates="",
                       max_flux_kgh=round(max(q)) if q else "",
                       notes="detections only (no no-plume list); coordinates to 0.001 deg"))
    return out


def he_labels(path: Path) -> list:
    by = defaultdict(lambda: defaultdict(set))   # (lat, lon) -> date -> {pos/neg}
    sens = defaultdict(set)
    for line in path.read_text().splitlines():
        m = HE_PAT.search(line)
        if m:
            key = (float(m[4]), float(m[3]))
            by[key][f"{m[5][:4]}-{m[5][4:6]}-{m[5][6:]}"].add(m[1])
            sens[key].add(m[2])
    out = []
    for (lat, lon), days in by.items():
        ds = sorted(days)
        out.append(row(source="he2024_labels", source_id=f"{lat:.3f}_{lon:.3f}", lat=lat, lon=lon,
                       sector="Oil and Gas", sensors="/".join(sorted(sens[(lat, lon)])),
                       first_date=ds[0], last_date=ds[-1],
                       n_plume_dates=sum(v == {"pos"} for v in days.values()),
                       n_noplume_dates=sum(v == {"neg"} for v in days.values()),
                       notes="hand-labelled training scenes (two labellers); no flux"))
    return out


def irakulis(days_csv: Path) -> list:
    counts = defaultdict(Counter)
    if days_csv.exists():
        with open(days_csv) as f:
            for r in csv.DictReader(f):
                if r["unambiguous"] == "True":
                    counts[r["emitter"]][r["label"]] += 1
    out = []
    for e in IRAKULIS:
        c = counts[e["id"]]
        out.append(row(source="irakulis2022", source_id=e["id"], name=f"{e['field']} {e['type']}",
                       lat=e["lat"], lon=e["lon"], country="Turkmenistan", sector="Oil and Gas", sensors="S2",
                       first_date="2017-01-01", last_date="2020-12-01",
                       n_plume_dates=c["emission"], n_noplume_dates=c["no emission"],
                       notes=f"observed emission {e['oe']}% of clear S2 days 2017-2020 (Table S2); "
                             f"date counts = days read unambiguously from Fig. S7"
                             + ("; overlapping orbits, few days readable" if e["id"][0] in "AB" else "")))
    return out


def ch4net() -> list:
    out = []
    for line in CH4NET.splitlines():
        t, lon, lat, pct = line.split()
        lat, lon = float(lat), float(lon)
        ira = min(IRAKULIS, key=lambda e: km((e["lat"], e["lon"]), (lat, lon)))
        out.append(row(source="ch4net2024", source_id=t, name=f"= Irakulis {ira['id']}", lat=lat, lon=lon,
                       country="Turkmenistan", sector="Oil and Gas", sensors="S2",
                       first_date="2017-01-01", last_date="2021-12-31",
                       notes=f"{pct}% of 2021 S2 images with a plume (Table 2); hand masks 2017-2021 in "
                             f"vaughan2024/ch4net (npy, no metadata)"))
    return out


def varon() -> list:
    return [row(source="varon2021", source_id="hassi_messaoud", name="Hassi Messaoud well pad", lat=31.6585,
                lon=5.9053, country="Algeria", sector="Oil and Gas", sensors="S2", first_date="2019-10-09",
                last_date="2020-08-09", n_plume_dates=1, n_noplume_dates=4,
                notes="101 detections of 121 passes 9 Oct 2019 - 9 Aug 2020; dated list not published"),
            row(source="varon2021", source_id="korpezhe", name="Korpezhe compressor station", lat=38.4939,
                lon=54.1977, country="Turkmenistan", sector="Oil and Gas", sensors="S2", first_date="2015-08-29",
                last_date="2020-10-26", n_plume_dates=2, n_noplume_dates=4,
                notes="68 detections of 291 passes 2015-2020; dated list not published")]


def guanter(folder: Path) -> list:
    out = []
    for f in sorted(folder.glob("MethaneSAT_plumes_FigA*.csv")):
        with open(f) as fh:
            for i, r in enumerate(csv.DictReader(fh)):
                region, _, day = r["Collection"].rpartition(", ")
                d = datetime.strptime(day.strip(), "%d-%b-%Y").date().isoformat()
                out.append(row(source="guanter2026", source_id=f"{f.stem[-5:]}_{i}", name=region,
                               lat=round(float(r["latitude"]), 5), lon=round(float(r["longitude"]), 5),
                               sector="Oil and Gas", sensors="MethaneSAT", first_date=d, last_date=d,
                               n_plume_dates=1,
                               notes=f"Q column as published: {float(r['Q (kg/h)']):.4g} (header says kg/h; "
                                     f"magnitude suggests another unit, check paper); collection {r['Collection_ID']}"))
    return out


def schuit_tropomi(path: Path) -> list:
    out = []
    with open(path) as f:
        for i, r in enumerate(csv.DictReader(f)):
            d = f"{r['date'][:4]}-{r['date'][4:6]}-{r['date'][6:]}"
            out.append(row(source="schuit2023_tropomi", source_id=str(i), lat=float(r["lat"]), lon=float(r["lon"]),
                           sector=r["estimated_source_type"], sensors="TROPOMI", first_date=d, last_date=d,
                           n_plume_dates=1, max_flux_kgh=round(float(r["source_rate_t/h"]) * 1000),
                           notes="TROPOMI detection: position uncertain at the km scale"))
    return out


def schuit_highres(path: Path) -> list:
    out = []
    with open(path) as f:
        for r in csv.DictReader(f):
            d = r["datetime_utc"][:10]
            out.append(row(source="schuit2023_highres", source_id=r["name"], name=r["name"],
                           lat=float(r["lat_center"]), lon=float(r["lon_center"]), sensors=r["instrument"],
                           first_date=d, last_date=d, n_plume_dates=1,
                           notes=f"scene footprint {r['lat_min']}..{r['lat_max']} N, {r['lon_min']}..{r['lon_max']} E; "
                                 "source somewhere inside"))
    return out


# Naus et al. 2023 SI Table S4: name, lat, lon, 2020 plume count, plume % of good days, Qav t/h, type
NAUS = """R01 32.8414 3.2428 34 72.3 5.26 Pit_flare Hassi_R'Mel
M01 31.7570 6.1689 5 4.2 4.43 Ground_flare Hassi_Messaoud
M02 31.6166 5.9671 5 4.2 6.71 Ground_flare Hassi_Messaoud
M03a 31.7777 5.9951 102 90.3 3.91 Ground_flare Hassi_Messaoud
M03b 31.7687 6.0003 47 43.9 3.86 Ground_flare Hassi_Messaoud
M04 31.7333 5.9678 28 25.2 3.31 Ground_flare Hassi_Messaoud
M05 31.7563 5.9425 14 13.1 2.19 Ground_flare Hassi_Messaoud
M06 31.8639 6.1730 3 2.5 32.54 Production_well Hassi_Messaoud
M07 31.1637 5.9652 1 0.8 8.23 Ground_flare Hassi_Messaoud
M08 31.6585 5.9053 71 60.7 8.39 Ground_flare Hassi_Messaoud
M09 31.7458 5.9027 61 59.2 3.38 Ground_flare Hassi_Messaoud"""


def naus() -> list:
    out = []
    for line in NAUS.splitlines():
        n, lat, lon, cnt, pct, q, typ, field = line.split()
        out.append(row(source="naus2023", source_id=n, name=f"{field.replace('_', ' ')} {typ.replace('_', ' ')}",
                       lat=float(lat), lon=float(lon), country="Algeria", sector="Oil and Gas", sensors="S2",
                       first_date="2020-01-01", last_date="2020-12-31", n_plume_dates=int(cnt),
                       max_flux_kgh=round(float(q) * 1000),
                       notes=f"{pct}% of good S2 days in 2020 had a plume; flux = 2020 mean on plume days "
                             "(SI Table S4); dated series only in Fig. S5"))
    out.append(row(source="naus2023", source_id="M06_ghgsat", name="Hassi Messaoud inactive flare near M06",
                   lat=31.843, lon=6.143, country="Algeria", sector="Oil and Gas", sensors="GHGSat/S2",
                   first_date="2020-01-01", last_date="2020-12-31", n_plume_dates=11, max_flux_kgh=5100,
                   notes="plumes in all 5 GHGSat-C1 scenes (0.4-1.2 t/h) and 6 S2 days (2.5-5.1 t/h); "
                         "no S2 plume on 2020-11-07 and 2020-11-14 (SI Sect. S3)"))
    return out


def cusworth(path: Path) -> list:
    by = defaultdict(list)
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["plume_lat"]:
                by[r["source_id"]].append(r)
    out = []
    for sid, v in by.items():
        days = sorted({(datetime(1899, 12, 30) + timedelta(days=float(r["date"]))).date().isoformat() for r in v})
        q = [float(r["qplume"]) for r in v if r["qplume"]]
        out.append(row(source="cusworth2022", source_id=sid, name=v[0]["candidate_id"][:3],
                       lat=round(sum(float(r["plume_lat"]) for r in v) / len(v), 5),
                       lon=round(sum(float(r["plume_lon"]) for r in v) / len(v), 5),
                       country="United States of America", sensors="airborne (GAO/AVIRIS-NG)",
                       first_date=days[0], last_date=days[-1], n_plume_dates=len(days),
                       max_flux_kgh=round(max(q)) if q else "",
                       notes="Carbon Mapper airborne plumes; most are below Sentinel-2/Landsat detection "
                             "(~1-2 t/h), see max_flux_kgh"))
    return out


def pi_list(path: Path) -> list:
    out, header, seen = [], None, set()
    for line in path.read_text().splitlines():
        s = line.strip()
        if s.startswith("#"):
            t = s.lstrip("#").strip()
            if t and not t.startswith(("─", "(", "NOTE", "Format", "Tiers", "Each", "BENCH", "200", "where",
                                       "acquisitions", "preference", "T4 ", "the highest", "positive yet",
                                       "but shows")) and not re.match(r"^\d+ —", t):
                header = t
            continue
        p = s.split()
        if len(p) >= 4 and header:
            key = (header, round(float(p[1]), 4), round(float(p[2]), 4))
            if key in seen:
                continue
            seen.add(key)
            cite = re.search(r"\(([^()]*\d{4}[^()]*)\)\s*$", header)
            out.append(row(source="pi_list", source_id=f"pi_{len(out) + 1}", name=header, lat=float(p[1]),
                           lon=float(p[2]), sensors=p[0], notes=f"citation: {cite[1]}" if cite else ""))
    # one row per site position (sensors merged)
    merged = {}
    for r in out:
        k = (r["name"], round(r["lat"], 3), round(r["lon"], 3))
        if k in merged:
            merged[k]["sensors"] = "/".join(sorted(set(merged[k]["sensors"].split("/")) | {r["sensors"]}))
        else:
            merged[k] = r
    return list(merged.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=Path("/home/disk/hermes00/hikarim/MethaneBench/data"),
                    help="MethaneBench data folder (sources in existing_studies/)")
    ap.add_argument("--pi-list", type=Path, default=REPO / "calibration_scenes.txt")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--merge-km", default=1.5, type=float)
    args = ap.parse_args()
    D = args.data

    rows = (mars(D / "existing_studies/mars_s2l/meta/validated_images_all.csv")
            + he_l5(D / "existing_studies/he2024/meta/L5_detections.csv")
            + he_labels(D / "existing_studies/he2024/meta/augmented_labelled_data_filelist.txt")
            + irakulis(D / "existing_studies/irakulis-loitxate2022/targets/irakulis_days.csv")
            + ch4net() + varon()
            + guanter(D / "existing_studies/guanter2026/supplement")
            + schuit_tropomi(D / "existing_studies/schuit2023/Schuit_etal2023_TROPOMI_all_plume_detections_2021.csv")
            + schuit_highres(D / "existing_studies/schuit2023/schuit2023_highres_scenes.csv")
            + naus()
            + cusworth(D / "existing_studies/cusworth2022/carbonmapper_ch4_plumelist_2020_2021.csv")
            + pi_list(args.pi_list))

    # group into sites, strongest-labelled rows first
    order = sorted(range(len(rows)), key=lambda i: -(rows[i]["n_plume_dates"] or 0))
    sites = []
    for i in order:
        p = (float(rows[i]["lat"]), float(rows[i]["lon"]))
        s = next((s for s in sites if km(s["pos"], p) < args.merge_km), None)
        if s is None:
            sites.append(s := dict(pos=p, members=[]))
        s["members"].append(i)
    for n, s in enumerate(sites, 1):
        for i in s["members"]:
            rows[i]["site_id"] = f"S{n:04d}"

    args.out.mkdir(parents=True, exist_ok=True)
    with open(args.out / "emitter_locations.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["site_id"] + FIELDS)
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["site_id"], r["source"])))

    srcs = sorted({r["source"] for r in rows})
    with open(args.out / "emitter_sites.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site_id", "lat", "lon", "country", "sector", "names", "n_sources", "sources"]
                   + [f"{s}_plume_dates" for s in srcs] + [f"{s}_noplume_dates" for s in srcs])
        for n, s in enumerate(sites, 1):
            m = [rows[i] for i in s["members"]]
            per = defaultdict(lambda: [0, 0])
            for r in m:
                per[r["source"]][0] += r["n_plume_dates"] or 0
                per[r["source"]][1] += r["n_noplume_dates"] or 0
            country = next((r["country"] for r in m if r["country"]), "")
            sector = next((r["sector"] for r in m if r["sector"]), "")
            names = "; ".join(dict.fromkeys(r["name"] for r in m if r["name"]))[:200]
            w.writerow([f"S{n:04d}", round(s["pos"][0], 5), round(s["pos"][1], 5), country, sector, names,
                        len(per), "/".join(sorted(per))]
                       + [per[x][0] if x in per else "" for x in srcs] + [per[x][1] if x in per else "" for x in srcs])

    print(f"{len(rows)} source locations -> {len(sites)} sites ({args.merge_km} km) in {args.out}")
    print("locations per source:", dict(Counter(r["source"] for r in rows)))
    multi = Counter(len({rows[i]["source"] for i in s["members"]}) for s in sites)
    print("sites by number of sources:", dict(sorted(multi.items())))


if __name__ == "__main__":
    main()
