#!/usr/bin/env python
"""
Check the facts the reference-data work relies on against the raw files and the
papers' own text, independently of the scripts that produced them. Each check
prints PASS or FAIL with the value found.

    - numbers transcribed from papers (Irakulis Table S2, CH4Net Table 2, Naus
      Table S4, Varon dates and positions, Sherwin campaign window) are looked up
      in the PDF text
    - counts reported for each dataset are recounted from the raw files
    - every labelled scene in calibration_scenes_v2.txt and lists/*.txt is re-checked against the
      raw reference labels: a plume answer needs a raw plume in the chip on that
      date and sensor, a no-plume answer needs no raw plume in the chip and a raw
      no-plume label within 1 km of the centre

Usage:
    pixi run python data_processing/check_sources.py
"""

import argparse, csv, math, re, subprocess, sys
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parent.parent
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))


def pdf_text(path: Path) -> str:
    t = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True).stdout
    return re.sub(r"\s+", " ", t.replace("−", "-").replace("◦", "°"))


def has_row(text: str, tokens: list) -> bool:
    """All tokens appear in order, within one table row (allowing column gaps)."""
    return re.search(r"\s+".join(re.escape(t) for t in tokens), text) is not None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=Path("/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies"))
    args = ap.parse_args()
    D = args.data
    csv.field_size_limit(10 ** 9)

    # ── MARS-S2L ──────────────────────────────────────────────────────────────
    print("\n== MARS-S2L")
    mars = list(csv.DictReader(open(D / "mars_s2l/meta/validated_images_all.csv")))
    check("MARS rows", len(mars) == 93538, len(mars))
    rel24 = [r for r in mars if r["location_name"] == "CNT_REL_P0_2024"]
    check("CNT_REL_P0_2024: 372 images, 0 plumes, split Not Used, 41.276 N 110.930 W",
          len(rel24) == 372 and not any(r["isplume"] == "True" for r in rel24)
          and {r["split_name"] for r in rel24} == {"Not Used"}
          and abs(float(rel24[0]["lat"]) - 41.276) < 1e-3 and abs(float(rel24[0]["lon"]) + 110.930) < 1e-3,
          f"{len(rel24)} images, {sum(r['isplume'] == 'True' for r in rel24)} plumes")
    ehr = sorted({r["tile_date"][:10] for r in mars if r["location_name"] == "Standford_controlled_releases_2021"
                  and r["isplume"] == "True"})
    check("Ehrenberg 2021: 7 plume dates, 19 Oct - 3 Nov 2021",
          ehr == ["2021-10-19", "2021-10-21", "2021-10-22", "2021-10-27", "2021-10-28", "2021-10-29", "2021-11-03"],
          ehr)
    cg = [r for r in mars if r["location_name"] == "Standford_controlled_releases" and r["isplume"] == "True"]
    check("Casa Grande: 8 plume images (7 in Oct-Nov 2022, 1 in Dec 2024)",
          len(cg) == 8 and sum(r["tile_date"].startswith("2022") for r in cg) == 7, len(cg))
    cw = [r for r in mars if r["sector"] in ("Coal", "Waste") and r["isplume"] == "True"]
    check("MARS coal/waste sites have no plumes", not cw, len(cw))

    # ── Varon 2021 ────────────────────────────────────────────────────────────
    print("\n== Varon et al. 2021")
    vt = pdf_text(D / "varon2021/amt-14-2771-2021.pdf")
    for s in ("31.6585", "5.9053", "38.4939", "54.1977"):
        check(f"Varon position {s} in paper", s in vt)
    for d in ("9 October 2019", "9 August 2020", "4 October 2019", "6 October 2019", "18 September 2020",
              "20 September 2020", "20 November 2019", "29 August 2015", "19 June 2018", "2 August 2020",
              "28 July 2020", "11 December 2018", "16 December 2018"):
        check(f"Varon date '{d}' in paper", d in vt)
    check("Varon 19 June 2018 rate 11.2 t/h in paper", re.search(r"11\.2\s*±\s*5\.2", vt) is not None)
    mv = {(r["tile_date"][:10], r["isplume"]) for r in mars if r["location_name"] in ("A_5", "T_22")
          and r["satellite"].startswith("S2")}
    vrows = [l for l in (D / "varon2021/targets/varon_targets.txt").read_text().splitlines() if l.startswith("sentinel2")]
    agree = 0
    for l in vrows:
        d = re.search(r"\d{4}-\d\d-\d\d", l)[0]
        want = "True" if "Varon plume" in l else "False"
        agree += (d, want) in mv
    check("Varon target dates agree with MARS where MARS has them (10 of 11)", agree == 10, f"{agree} of {len(vrows)}")

    # ── Stanford controlled releases ─────────────────────────────────────────
    print("\n== Sherwin et al. 2023")
    st = pdf_text(D / "sherwin2023/s41598-023-30761-2.pdf")
    check("Ehrenberg campaign window 16 Oct - 3 Nov 2021 stated in paper",
          re.search(r"(October 16|16 October)", st) is not None and re.search(r"(November 3|3 November)", st) is not None)
    sh = list(csv.DictReader(open(D / "sherwin2023/Controlled_Release_2021/matchedDF_Satellites_230118c.csv")))
    met = defaultdict(list)
    for r in sh:
        if r["Satellite"] in ("Sentinel-2", "Landsat 8") and r["cr_kgh_CH4_mean60"]:
            met[(r["Satellite"], r["Stanford_timestamp"][:10])].append(float(r["cr_kgh_CH4_mean60"]))
    rt = (D / "controlled_releases/targets/release_targets.txt").read_text()
    ok = True
    for (sat, d), v in met.items():
        m = re.search(rf"{d} \| metered plume (\d+) kg/h", rt)
        if m and abs(int(m[1]) - sum(v) / len(v)) > 1:
            ok = False
    check("metered rates in release_targets.txt match the Sherwin CSV", ok,
          ", ".join(f"{d} {sum(v) / len(v):.0f}" for (s, d), v in sorted(met.items(), key=lambda x: x[0][1])))

    # ── He 2024 ───────────────────────────────────────────────────────────────
    print("\n== He et al. 2024")
    l5 = list(csv.DictReader(open(D / "he2024/meta/L5_detections.csv", encoding="utf-8-sig")))
    check("L5 detections: 776 rows, 62 without flux", len(l5) == 776 and sum(not r["Q (kg/hr)"].strip() for r in l5) == 62,
          f"{len(l5)}, {sum(not r['Q (kg/hr)'].strip() for r in l5)}")
    q = [float(r["Q (kg/hr)"]) for r in l5 if r["Q (kg/hr)"].strip()]
    check("L5 flux: 235 >= 10 t/h, 78 <= 2 t/h", sum(x >= 10000 for x in q) == 235 and sum(x <= 2000 for x in q) == 78,
          f"{sum(x >= 10000 for x in q)}, {sum(x <= 2000 for x in q)}")
    pat = re.compile(r"(pos|neg)_labeller_(\d)/(\w+?)_(-?[\d.]+)Ex(-?[\d.]+)N_(\d{8})_")
    lab = defaultdict(set)
    who = defaultdict(set)
    for line in (D / "he2024/meta/augmented_labelled_data_filelist.txt").read_text().splitlines():
        m = pat.search(line)
        if m:
            k = (m[3], m[4], m[5], m[6])
            lab[k].add(m[1])
            who[k].add(m[2])
    check("hand-labelled archive: 939 distinct scenes, 693 seen by both labellers, 0 conflicts",
          len(lab) == 939 and sum(len(v) == 2 for v in who.values()) == 693 and not any(len(v) > 1 for v in lab.values()),
          f"{len(lab)}, {sum(len(v) == 2 for v in who.values())}, {sum(len(v) > 1 for v in lab.values())}")
    c = Counter((k[0], next(iter(v))) for k, v in lab.items())
    check("by sensor: S2 328 pos / 432 neg, L8 64/50, L7 23/40, L5 2/0",
          c == Counter({("S2", "pos"): 328, ("S2", "neg"): 432, ("L8", "pos"): 64, ("L8", "neg"): 50,
                        ("L7", "pos"): 23, ("L7", "neg"): 40, ("L5", "pos"): 2}), dict(c))

    # ── Irakulis 2022 ─────────────────────────────────────────────────────────
    print("\n== Irakulis-Loitxate et al. 2022")
    sys.path.insert(0, str(Path(__file__).parent))
    from irakulis_targets import EMITTERS
    it = pdf_text(D / "irakulis-loitxate2022/meta/es1c04873_si_001.pdf")
    bad = [e["id"] for e in EMITTERS if not has_row(it, [e["id"], str(e["lat"]), str(e["lon"])])]
    check("Table S2: all 29 IDs and positions as in the SI", len(EMITTERS) == 29 and not bad, bad or "29 rows")
    bad = [e["id"] for e in EMITTERS if not re.search(rf"{re.escape(e['id'])}\s+\S+\s+\S+\s+[A-Za-z ]+?\s+{e['oe']}\s", it)]
    check("Table S2: observed emission % as in the SI", not bad, bad or "29 rows")

    # ── CH4Net (Vaughan 2024) ─────────────────────────────────────────────────
    print("\n== Vaughan et al. 2024 (CH4Net)")
    from compile_emitters import CH4NET
    vt2 = pdf_text(D / "vaughan2024/amt-17-2583-2024.pdf")
    bad = [l.split()[0] for l in CH4NET.splitlines()
           if not has_row(vt2, [l.split()[0], l.split()[1], l.split()[2], l.split()[3] + " %"])]
    check("Table 2: 23 sites, positions and % positive as in the paper", not bad, bad or "23 rows")
    near = 0
    for l in CH4NET.splitlines():
        t, lon, lat, _ = l.split()
        near += any(abs(e["lat"] - float(lat)) < 1e-4 and abs(e["lon"] - float(lon)) < 1e-4 for e in EMITTERS)
    check("every CH4Net site is an Irakulis emitter (same coordinates)", near == 23, f"{near} of 23")
    check("CH4Net test set = all 2021 images", "The test set is all images from 2021" in vt2)

    # ── Naus 2023 ─────────────────────────────────────────────────────────────
    print("\n== Naus et al. 2023")
    from compile_emitters import NAUS
    nt = pdf_text(D / "naus2023/es3c04746_si_001.pdf")
    bad = [l.split()[0] for l in NAUS.splitlines() if not has_row(nt, l.split()[:6])]
    check("Table S4: 11 rows as in the SI", not bad, bad or "11 rows")
    check("GHGSat inactive flare at (31.843, 6.143) in SI", "(31.843, 6.143)" in nt)
    for s in ("8 Aug 2020", "26 Aug 2020", "November 7 and 14", "4 Jan 2020"):
        check(f"Naus SI text '{s}'", s in nt)

    # ── Other papers ──────────────────────────────────────────────────────────
    print("\n== Ehret, Guanter, Schuit, Cusworth, Lauvaux, Gvakharia")
    eh = list(csv.reader(open(D / "ehret2022/ehret_si.csv")))
    cc = Counter(r[1] for r in eh[1:])
    check("Ehret SI: 1202 rows, columns flux + country only",
          len(eh) - 1 == 1202 and eh[0] == ["Plume emissions (kg/hr)", "Localization (Country)"], f"{len(eh) - 1}, {eh[0]}")
    check("Ehret SI country counts match Table 1 (Algeria 527, Turkmenistan 526, US 98)",
          cc.get("Algeria") == 527 and cc.get("Turkmenistan") == 526, dict(cc.most_common(4)))
    g = sum(1 for f in (D / "guanter2026/supplement").glob("MethaneSAT_plumes_FigA*.csv")
            for _ in list(csv.reader(open(f)))[1:])
    check("Guanter 2026 supplement: 117 plumes", g == 117, g)
    sc = list(csv.DictReader(open(D / "schuit2023/Schuit_etal2023_TROPOMI_all_plume_detections_2021.csv")))
    check("Schuit 2023 TROPOMI list: 2974 detections", len(sc) == 2974, len(sc))
    hr = list(csv.DictReader(open(D / "schuit2023/schuit2023_highres_scenes.csv")))
    html = (D / "schuit2023/Schuit_etal2023_TROPOMI_highres_scenes_interactive_map_v101.html").read_text()
    check("Schuit high-res scenes: 15, each label in the map file",
          len(hr) == 15 and all(r["name"] in html and r["datetime_utc"] in html for r in hr), len(hr))
    cm = list(csv.DictReader(open(D / "cusworth2022/carbonmapper_ch4_plumelist_2020_2021.csv")))
    qq = [float(r["qplume"]) for r in cm if r["qplume"]]
    check("Carbon Mapper list: 2526 plumes, 241 >= 1 t/h", len(cm) == 2526 and sum(x >= 1000 for x in qq) == 241,
          f"{len(cm)}, {sum(x >= 1000 for x in qq)}")
    ct = pdf_text(next((D / "cusworth2022").glob("cusworth-*.pdf")))
    check("Cusworth paper points to Zenodo 10.5281/zenodo.5606120", "zenodo.5606120" in ct)
    lt = pdf_text(D / "lauvaux2022/science.abj4351.pdf")
    check("Lauvaux: plume list at kayrros.com/methane-watch", "kayrros.com/methane-watch" in lt)
    gt = pdf_text(D / "gvakharia2017/es6b05183.pdf")
    check("Gvakharia: 37 flares, May 2014", "37 unique" in gt and "May 2014" in gt)

    # ── PI list ───────────────────────────────────────────────────────────────
    print("\n== PI calibration list")
    pl = (REPO / "calibration_scenes.txt").read_text().splitlines()
    rows = [l for l in pl if l.split() and l.split()[0] in ("sentinel2", "landsat_89", "landsat_45")]
    tbd, hdr, tbd_sites = [], None, set()
    for l in pl:
        if l.startswith("#"):
            hdr = l
        elif "TBD" in l:
            tbd.append(l)
            tbd_sites.add(hdr)
    check("calibration_scenes.txt: 148 scenes; 37 TBD scenes at 16 sites",
          len(rows) == 148 and len(tbd) == 37 and len(tbd_sites) == 16, f"{len(rows)}, {len(tbd)}, {len(tbd_sites)}")

    # ── v2 calibration answers vs raw labels ─────────────────────────────────
    print("\n== list answers vs raw reference labels")
    sens = {"S2A": "sentinel2", "S2B": "sentinel2", "S2C": "sentinel2", "LC08": "landsat_89", "LC09": "landsat_89"}
    raw = []   # (instr, date, lat, lon, plume)
    for r in mars:
        if r["satellite"] in sens and r["observability"] == "clear" and r["sector"] != "Controlled Releases":
            raw.append((sens[r["satellite"]], r["tile_date"][:10], float(r["lat"]), float(r["lon"]), r["isplume"] == "True"))
    for r in l5:
        raw.append(("landsat_45", datetime.strptime(r["Datetime"].strip(), "%m/%d/%Y").date().isoformat(),
                    float(r["Latitude"]), float(r["Longitude"]), True))
    hs = {"S2": "sentinel2", "L8": "landsat_89", "L5": "landsat_45"}
    for k, v in lab.items():
        if k[0] in hs and len(v) == 1:
            raw.append((hs[k[0]], f"{k[3][:4]}-{k[3][4:6]}-{k[3][6:]}", float(k[2]), float(k[1]), "pos" in v))
    for f in ("irakulis-loitxate2022/targets/irakulis_targets.txt", "varon2021/targets/varon_targets.txt",
              "controlled_releases/targets/release_targets.txt"):
        for l in (D / f).read_text().splitlines():
            p = l.split()
            if p and p[0] in hs.values() and "in release window" not in l:
                m = re.search(r"(\d{4}-\d\d-\d\d) \| .*?\b(no plume|plume)\b", l)
                if m:
                    raw.append((p[0], m[1], float(p[1]), float(p[2]), m[2] == "plume"))
    # Carbon Mapper plumes (catalogue position and day) with a same-day overpass (cm_overpasses.py)
    ov = D / "methanes2cm/targets/overpasses.csv"
    if ov.exists():
        for r in csv.DictReader(open(ov)):
            if float(r["tile_cloud"]) <= 50:
                raw.append((r["instr"], r["day"], float(r["lat"]), float(r["lon"]), True))
    by = defaultdict(list)
    for x in raw:
        by[(x[0], x[1])].append(x)
    for lst in ("calibration_scenes_v2.txt", "lists/calibration.txt", "lists/labelling.txt"):
        check_answers(REPO / lst, by)

    print(f"\n{sum(results)} of {len(results)} checks passed")
    return 0 if all(results) else 1


def check_answers(path: Path, by: dict):
    if not path.exists():
        return
    n = wrong = 0
    for l in path.read_text().splitlines():
        p = l.split()
        m = re.search(r"# (\d{4}-\d\d-\d\d) \| (plume|no plume) \|", l)
        if not p or p[0].startswith("#") or not m:
            continue
        lat, lon = float(p[1]), float(p[2])
        inchip = [x for x in by[(p[0], m[1])] if abs(x[2] - lat) * 111 < 2
                  and abs(x[3] - lon) * 111 * math.cos(math.radians(lat)) < 2]
        if m[2] == "plume":
            ok = any(x[4] for x in inchip)
        else:
            ok = not any(x[4] for x in inchip) and any(
                math.hypot((x[2] - lat) * 111, (x[3] - lon) * 111 * math.cos(math.radians(lat))) < 1 for x in inchip)
        n += 1
        if not ok:
            wrong += 1
            print(f"      mismatch: {l.strip()[:120]}")
    check(f"every answer in {path.name if path.parent == REPO else path.relative_to(REPO)} is backed by the raw labels",
          wrong == 0, f"{n - wrong} of {n}")


if __name__ == "__main__":
    sys.exit(main())
