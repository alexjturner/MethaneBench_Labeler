#!/usr/bin/env python
"""
Digitize the per-day Sentinel-2 emission record of the 29 west Turkmenistan
emitters in Irakulis-Loitxate et al. 2022 and build a labeling target list:

    Irakulis-Loitxate, Guanter, Maasakkers, Zavala-Araiza & Aben 2022, ES&T 56,
    2143-2152, doi:10.1021/acs.est.1c04873. Supporting Information:
      Table S2   emitter ID, lat, lon, type, observed emission %, field
      Fig. S7    per emitter, one vertical line per clear Sentinel-2 day,
                 Jan 2017 - Dec 2020: green no emission, red emission,
                 orange active flaring

The paper gives no dated list, so dates are read from the Fig. S7 raster
(4 pages, 8 + 8 + 8 + 5 panels in Table S2 order):

  1. Each panel's x axis is calibrated by a least-squares fit to its tick marks
     (Jan 1 2017, Jul 1 2017, ... Jul 1 2020, Dec 1 2020).
  2. The actual Sentinel-2 acquisition days over each emitter come from Earth
     Engine (COPERNICUS/S2_HARMONIZED). Each day is placed on the axis and the
     colour under it read. Only days with no other acquisition within
     --min-sep-px pixels are kept (about 1.6 days per pixel), so a line is
     assigned to a day only when no other day could have drawn it.

Emitters closer than --merge-km share a chip. A chip day is a plume if any of
its emitters is red, no plume only if every Irakulis emitter inside the chip
(--half-km box) is green, and is skipped if a member is orange (flaring) or
unreadable. Days where MARS-S2L has the same day and disagrees are dropped
(--keep-mars-conflicts to keep them); each target says whether MARS agrees.
Goturdepe and Barsa-Gelmez (A.x, B.x) lie where two Sentinel-2 orbits overlap,
so acquisitions are 1-2 days apart and almost none can be read unambiguously. For each chip the targets come from
the year with most plume days: up to --k-plume plume and --k-clear no-plume
days, spread through the year.

Outputs:
    <out>/irakulis_days.csv        every emitter x acquisition day read from the figure
    <out>/irakulis_targets.txt     targets (calibration list format, acq_idx -1)
    <out>/irakulis_check.txt       agreement with MARS-S2L (and Varon 2021) on shared days

Usage:
    pixi run python data_processing/irakulis_targets.py es1c04873_si_001.pdf --out irakulis_targets \\
        --mars validated_images_all.csv
    pixi run python data_processing/gee_fetch.py --calibration irakulis_targets/irakulis_targets.txt --all --out imagery_irakulis
"""

import argparse, csv, math, re, subprocess, tempfile
from collections import Counter, defaultdict
from datetime import date, datetime, timezone
from pathlib import Path

import numpy as np
from PIL import Image

# Table S2 (Supporting Information p. S18), in Fig. S7 panel order
TABLE_S2 = """
A.1 39.50741 53.58981 Ground_flare 29 Goturdepe
A.2 39.49687 53.6367 Ground_flare 20 Goturdepe
A.3 39.4968 53.63771 Ground_flare 29 Goturdepe
A.4 39.52148 53.77274 Pit_flare 1 Goturdepe
A.5 39.52137 53.77903 Ground_flare 1 Goturdepe
A.6 39.4739 53.74292 Ground_flare 1 Goturdepe
A.7 39.46428 53.78836 Pit_flare 21 Goturdepe
A.8 39.4616 53.77502 Undefined 27 Goturdepe
A.9 39.45965 53.77921 Undefined 3 Goturdepe
A.10 39.44955 53.68117 Pipeline 9 Goturdepe
B.1 39.36045 53.76506 Undefined 18 Barsa-Gelmez
B.2 39.38584 53.83516 Ground_flare 2 Barsa-Gelmez
B.3 39.37841 53.83704 Ground_flare 14 Barsa-Gelmez
B.4 39.35498 53.87509 Ground_flare 10 Barsa-Gelmez
C.1 38.85515 54.23498 Ground_flare 7 Gogerendag
C.2 38.85308 54.23684 Ground_flare 10 Gogerendag
D.1 38.57959 54.20931 Ground_flare 1 Korpeje
D.2 38.55747 54.20049 Ground_flare 41 Korpeje
D.3 38.55849 54.20353 Pit_flare 26 Korpeje
D.4 38.51871 54.20393 Ground_flare 7 Korpeje
D.5 38.50798 54.19769 Ground_flare 8 Korpeje
D.6 38.50629 54.1976 Ground_flare 7 Korpeje
D.7 38.49393 54.19764 Ground_flare 39 Korpeje
E.1 38.33078 54.02832 Ground_flare 42 Gamyshlja_Gunorta
E.2 38.36017 54.03149 Pipeline 10 Gamyshlja_Gunorta
F.1 37.90825 53.89857 Elevated_flare 48 Keymir
F.2 37.9286 53.91623 Pit_flare 12 Keymir
F.3 37.92913 53.92431 Pit_flare 15 Keymir
G.1 37.71665 53.92702 Pit_flare 38 Akpatlavuk
"""
EMITTERS = [dict(id=p[0], lat=float(p[1]), lon=float(p[2]), type=p[3].replace("_", " "), oe=int(p[4]),
                 field=p[5].replace("_", " ")) for p in (l.split() for l in TABLE_S2.strip().splitlines())]
FIG_PAGES = (10, 11, 12, 13)     # SI pages holding Fig. S7
TICKS = [date(2017, 1, 1), date(2017, 7, 1), date(2018, 1, 1), date(2018, 7, 1), date(2019, 1, 1),
         date(2019, 7, 1), date(2020, 1, 1), date(2020, 7, 1), date(2020, 12, 1)]
VARON_D7 = {"2018-06-19": "plume", "2018-12-11": "no plume", "2018-12-16": "no plume",
            "2020-07-28": "no plume", "2020-08-02": "no plume"}   # Varon et al. 2021, same source as D.7


# ── Figure ────────────────────────────────────────────────────────────────────

def classify(px: np.ndarray) -> np.ndarray:
    """Per pixel: 0 white/other, 1 green, 2 red, 3 orange, 4 grey (frame/ticks)."""
    r, g, b = (px[..., i].astype(int) for i in range(3))
    out = np.zeros(r.shape, int)
    out[(g - r > 60) & (g - b > 60)] = 1
    out[(r - g > 60) & (r - b > 60) & (g < 170)] = 2
    out[(r > 200) & (g > 120) & (g < 225) & (r - b > 120) & (g - b > 60)] = 3
    out[(abs(r - g) < 12) & (abs(g - b) < 12) & (r < 215)] = 4
    return out


def panels(img: np.ndarray) -> list:
    """[(top, bottom, left, right, (a, b))] with x = a + b * days since 2017-01-01."""
    cls = classify(img)
    grey = cls == 4
    rows = np.where((img.astype(int).sum(2) < 700).mean(1) > 0.8)[0]   # frame lines: almost no white
    lines = [r for i, r in enumerate(rows) if i == 0 or r != rows[i - 1] + 1]   # first row of each line
    out = []
    for top, bot in zip(lines[0::2], lines[1::2]):
        band = grey[top:bot + 1]
        cols = np.where(band.mean(0) > 0.8)[0]
        left, right = cols[0], cols[-1]
        # tick marks: grey just below the bottom frame line (skip the line's own thickness)
        below = bot + 1
        while (img[below, left + 5: right - 5].astype(int).sum(1) < 700).mean() > 0.5:
            below += 1
        tick_row = grey[below + 1: below + 4].any(0)
        xs = np.where(tick_row)[0]
        groups = np.split(xs, np.where(np.diff(xs) > 1)[0] + 1)
        centers = [g.mean() for g in groups if len(g) and left - 3 <= g.mean() <= right + 3]
        if len(centers) != len(TICKS):
            raise SystemExit(f"panel at rows {top}-{bot}: found {len(centers)} ticks, expected {len(TICKS)}")
        days = np.array([(t - TICKS[0]).days for t in TICKS], float)
        b, a = np.polyfit(days, np.array(centers), 1)
        resid = np.abs(a + b * days - centers).max()
        out.append((top, bot, left, right, (a, b), resid))
    return out


def read_figure(pdf: Path) -> list:
    """[(emitter, img, panel)] in Table S2 order."""
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        for page in FIG_PAGES:
            subprocess.run(["pdfimages", "-png", "-f", str(page), "-l", str(page), str(pdf), f"{tmp}/p{page}"],
                           check=True)
            img = np.asarray(Image.open(next(Path(tmp).glob(f"p{page}-*.png"))).convert("RGB"))
            for p in panels(img):
                out.append((img, p))
    if len(out) != len(EMITTERS):
        raise SystemExit(f"found {len(out)} panels, expected {len(EMITTERS)}")
    return [(e, img, p) for e, (img, p) in zip(EMITTERS, out)]


def s2_days(lat: float, lon: float) -> list:
    import ee
    col = (ee.ImageCollection("COPERNICUS/S2_HARMONIZED").filterBounds(ee.Geometry.Point([lon, lat]))
           .filterDate("2017-01-01", "2020-12-02"))
    ts = col.aggregate_array("system:time_start").getInfo()
    return sorted({datetime.fromtimestamp(t / 1000, tz=timezone.utc).date() for t in ts})


def read_days(e: dict, img: np.ndarray, panel, days: list, min_sep_px: float) -> list:
    top, bot, left, right, (a, b), _ = panel
    cls = classify(img[top + 3: bot - 2, left + 1: right])          # inside the frame
    xs = [a + b * (d - TICKS[0]).days for d in days]
    rows = []
    for i, (d, x) in enumerate(zip(days, xs)):
        sep = min([abs(x - y) for j, y in enumerate(xs) if j != i] or [99])
        col = int(round(x)) - (left + 1)
        if not 0 <= col < cls.shape[1]:
            continue
        window = cls[:, max(col - 1, 0): col + 2]
        votes = Counter(int(v) for v in window.ravel() if v in (1, 2, 3))
        frac = sum(votes.values()) / window.size
        if frac < 0.3:
            label = "no line"                       # cloudy or no data that day
        else:
            top_c, n = votes.most_common(1)[0]
            label = {1: "no emission", 2: "emission", 3: "flaring"}[top_c]
            if n < 0.8 * sum(votes.values()):
                label = "mixed"
        rows.append(dict(emitter=e["id"], date=d.isoformat(), label=label, x_px=round(x, 1),
                         sep_px=round(sep, 1), unambiguous=sep >= min_sep_px))
    return rows


# ── Sites and targets ─────────────────────────────────────────────────────────

def km(a, b):
    return math.hypot((a["lat"] - b["lat"]) * 111.0, (a["lon"] - b["lon"]) * 111.0 * math.cos(math.radians(a["lat"])))


def spread(items: list, k: int) -> list:
    if len(items) <= k:
        return items
    return [items[round(i * (len(items) - 1) / (k - 1))] for i in range(k)] if k > 1 else [items[len(items) // 2]]


def in_chip(site: dict, e: dict, half_km: float) -> bool:
    return (abs(e["lat"] - site["lat"]) * 111.0 < half_km and
            abs(e["lon"] - site["lon"]) * 111.0 * math.cos(math.radians(site["lat"])) < half_km)


def chip_labels(site: dict, by_em: dict, half_km: float) -> dict:
    """date -> 'plume' / 'no plume'. Plume: a member is red and no member is flaring or
    unreadable. No plume: every Irakulis emitter inside the chip is green that day."""
    out = {}
    inside = [e for e in EMITTERS if in_chip(site, e, half_km)]
    dates = set.intersection(*(set(by_em[m["id"]]) for m in site["members"]))
    for d in dates:
        labs = [by_em[m["id"]][d] for m in site["members"]]
        if any(l is None for l in labs):
            continue
        if "emission" in labs and "flaring" not in labs and "mixed" not in labs:
            out[d] = "plume"
        elif all(by_em[e["id"]].get(d) == "no emission" for e in inside):
            out[d] = "no plume"
    return out


def mars_labels(path: Path, sites: list, radius_km: float) -> list:
    """Per site: {date: plume?} from MARS Sentinel-2 clear images within radius_km."""
    csv.field_size_limit(10 ** 9)
    out = [defaultdict(bool) for _ in sites]
    seen = [set() for _ in sites]
    with open(path) as f:
        for r in csv.DictReader(f):
            if not r["satellite"].startswith("S2") or r["observability"] != "clear":
                continue
            p = dict(lat=float(r["lat"]), lon=float(r["lon"]))
            for i, s in enumerate(sites):
                if km(s, p) < radius_km:
                    d = r["tile_date"][:10]
                    seen[i].add(d)
                    out[i][d] |= r["isplume"] == "True"
    return [{d: out[i][d] for d in seen[i]} for i in range(len(sites))]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdf", type=Path, help="Irakulis-Loitxate et al. 2022 SI (es1c04873_si_001.pdf)")
    ap.add_argument("--out", default="irakulis_targets", type=Path)
    ap.add_argument("--mars", type=Path, help="MARS-S2L validated_images_all.csv, for the agreement check")
    ap.add_argument("--project", default="buyouts-432422")
    ap.add_argument("--min-sep-px", default=2.5, type=float,
                    help="keep a day only if no other acquisition is this close on the axis (default: 2.5 px)")
    ap.add_argument("--merge-km", default=1.5, type=float)
    ap.add_argument("--half-km", default=2.0, type=float, help="chip half-width, as gee_fetch.py (default: 2.0)")
    ap.add_argument("--keep-mars-conflicts", action="store_true",
                    help="keep days where MARS-S2L has the same day and disagrees (default: drop them)")
    ap.add_argument("--mars-km", default=2.0, type=float, help="MARS locations this close count for the check")
    ap.add_argument("--k-plume", default=4, type=int)
    ap.add_argument("--k-clear", default=4, type=int)
    args = ap.parse_args()
    import ee
    ee.Initialize(project=args.project)
    args.out.mkdir(parents=True, exist_ok=True)

    figure = read_figure(args.pdf)
    all_rows = []
    for e, img, panel in figure:
        rows = read_days(e, img, panel, s2_days(e["lat"], e["lon"]), args.min_sep_px)
        n_lines = sum(r["label"] != "no line" for r in rows)
        print(f"{e['id']:5s} tick fit resid {panel[5]:.2f} px, {b_days(panel):.2f} d/px; "
              f"{len(rows)} S2 days, {n_lines} with a line, "
              f"{sum(r['unambiguous'] and r['label'] not in ('no line', 'mixed') for r in rows)} kept; "
              + ", ".join(f"{k} {v}" for k, v in Counter(r["label"] for r in rows if r["unambiguous"]).items()))
        all_rows += rows
    with open(args.out / "irakulis_days.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)

    by_em = defaultdict(dict)       # emitter -> date -> label (None if ambiguous/unreadable)
    for r in all_rows:
        ok = r["unambiguous"] and r["label"] not in ("no line", "mixed")
        if r["label"] != "no line":
            by_em[r["emitter"]][r["date"]] = r["label"] if ok else None

    sites = []
    for e in sorted(EMITTERS, key=lambda e: -e["oe"]):
        s = next((s for s in sites if km(s, e) < args.merge_km), None)
        if s:
            s["members"].append(e)
        else:
            sites.append(dict(lat=e["lat"], lon=e["lon"], members=[e]))

    check = ["# Irakulis Fig. S7 (digitized, chip level) vs MARS-S2L Sentinel-2 labels within "
             f"{args.mars_km} km, on shared days",
             "# A MARS plume may come from a source not in Irakulis' list, so 'Irakulis no plume, MARS plume'",
             "# is not necessarily a digitizing error; 'Irakulis plume, MARS no plume' is the stronger check.", ""]
    mars = mars_labels(args.mars, sites, args.mars_km) if args.mars else [{} for _ in sites]
    tot = Counter()
    lines = ["# Irakulis-Loitxate et al. 2022 labeling targets (written by irakulis_targets.py)",
             "# Source: ES&T 56:2143, doi:10.1021/acs.est.1c04873; Table S2 positions, dates digitized from Fig. S7",
             "# instrument  clat  clon  acq_idx(-1)  # date | Irakulis reference label", ""]
    n = Counter()
    for s in sites:
        ids = ",".join(m["id"] for m in s["members"])
        labs = chip_labels(s, by_em, args.half_km)
        c = Counter((labs[d], "plume" if mars[sites.index(s)][d] else "no plume")
                    for d in labs if d in mars[sites.index(s)])
        tot.update(c)
        check.append(f"{ids:16s} shared {sum(c.values()):3d}: " + ", ".join(
            f"Irakulis {a} / MARS {b}: {c[(a, b)]}" for a in ("plume", "no plume") for b in ("plume", "no plume")))
        if any(m["id"] == "D.7" for m in s["members"]):
            for d, v in VARON_D7.items():
                check.append(f"    Varon {d}: {v}; Irakulis chip {labs.get(d, 'not read')} "
                             f"(D.7 {by_em['D.7'].get(d, 'no line')})")
        mk = mars[sites.index(s)]
        agree = {d: ("MARS agrees" if ("plume" if mk[d] else "no plume") == v else "MARS disagrees")
                 if d in mk else "not in MARS" for d, v in labs.items()}
        if not args.keep_mars_conflicts:
            labs = {d: v for d, v in labs.items() if agree[d] != "MARS disagrees"}
        years = Counter(d[:4] for d, v in labs.items() if v == "plume")
        if not years:
            continue
        year = max(years, key=lambda y: (years[y], y))
        plume = spread(sorted(d for d, v in labs.items() if v == "plume" and d.startswith(year)), args.k_plume)
        clear = spread(sorted(d for d, v in labs.items() if v == "no plume" and d.startswith(year)), args.k_clear)
        m0 = s["members"][0]
        lines.append(f"# Irakulis {ids} {m0['field']} (Turkmenistan, Oil and Gas, "
                     f"{sum(v == 'plume' for v in labs.values())} Irakulis plume days 2017-2020)")
        for d in sorted(plume + clear):
            em = [m["id"] for m in s["members"] if by_em[m["id"]].get(d) == "emission"]
            ref = (f"Irakulis plume (Fig. S7 emission: {','.join(em)}; {agree[d]})" if labs[d] == "plume"
                   else f"Irakulis no plume (Fig. S7 no emission at every emitter in the chip; {agree[d]})")
            lines.append(f"sentinel2   {s['lat']:9.4f} {s['lon']:9.4f} {-1:5d}    # {d} | {ref}")
            n[labs[d]] += 1
        lines.append("")
    check.append("")
    check.append("all sites: " + ", ".join(f"Irakulis {a} / MARS {b}: {tot[(a, b)]}"
                                         for a in ("plume", "no plume") for b in ("plume", "no plume")))
    (args.out / "irakulis_targets.txt").write_text("\n".join(lines) + "\n")
    (args.out / "irakulis_check.txt").write_text("\n".join(check) + "\n")
    print("\n".join(check[4:]))
    print(f"{len(sites)} chip sites; targets {dict(n)} -> {(args.out / 'irakulis_targets.txt').resolve()}")


def b_days(panel) -> float:
    return 1 / panel[4][1]


if __name__ == "__main__":
    main()
