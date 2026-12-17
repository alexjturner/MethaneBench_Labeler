#!/usr/bin/env python
"""
Build calibration list v2: the PI's calibration set-up (calibration_scenes.txt,
left untouched) carried over to the larger set of reference datasets.

Rules
  * Every site in the PI's list is kept, at his position and in his order, with
    his mix of sensors and spread over the years. His "TBD" scenes take a labelled
    plume date from the middle of the chip's record (else a no-plume date, else the
    least cloudy Jun-Sep image of 2023, or 2010 for Landsat 5). Each of his scenes is replaced
    by the reference-labelled date nearest to it in time for the same sensor at
    that chip; where the chip has no labelled date for that sensor, his date is
    kept and the scene has no expected answer. A PI site whose chip has labelled
    plumes always gets at least one plume scene.
  * Further sites must be known emitter locations (or MARS sites analysts
    checked with no plumes, for the negative tier) and must not overlap a PI
    chip. They are placed in the PI's tiers:
        1  frequent emitters   plume on >= --frequent-frac of labelled dates
        2  moderate emitters   at least one labelled plume
        6  negative examples   MARS sites with no plumes
    picked with countries taken in turn, sites with several sources first.
  * Unlabelled scenes at known-emission sites go to a HOLD list (not served).

Reference labels (all under --data, one folder per study)
    mars_s2l/meta/validated_images_all.csv          MARS-S2L, clear images (controlled-release
                                                    sites come from the release list instead)
    he2024/meta/L5_detections.csv                   He et al. Landsat 5 plumes
    he2024/meta/augmented_labelled_data_filelist.txt He et al. hand labels
    irakulis-loitxate2022/targets/irakulis_targets.txt   Irakulis (chip-level, MARS-checked)
    varon2021/targets/varon_targets.txt             Varon dated scenes
    controlled_releases/targets/release_targets.txt Stanford releases (in-window no-plume skipped)
    reference_emitters/emitter_locations.csv        known emitter positions (compile_emitters.py)

A chip date (sensor, day, 4 x 4 km chip) is "plume" if any reference location in
the chip has a plume that day, and "no plume" only if the references in the chip
all say no plume and one of them is within --center-km of the chip centre.

Steps
    targets   write <out>/targets.txt (gee_fetch format, acq_idx -1) and <out>/targets.json
    (pull)    pixi run python data_processing/gee_fetch.py --calibration <out>/targets.txt --all --out <out>/imagery
    finalize  read the pull and write the calibration list and HOLD list (acq_idx into
              <out>/imagery/normalized). An unlabelled scene over --max-cloud is moved to the
              nearest clear acquisition in the same file; labelled ones are kept and flagged

Usage:
    pixi run python data_processing/build_calibration_v2.py targets --out $DATA/calibration_v2
    pixi run python data_processing/gee_fetch.py --calibration $DATA/calibration_v2/targets.txt \\
        --all --out $DATA/calibration_v2/imagery
    pixi run python data_processing/build_calibration_v2.py finalize --out $DATA/calibration_v2 \\
        --list calibration_scenes_v2.txt --hold hold_scenes_v2.txt
"""

import argparse, csv, json, math, random, re
from collections import Counter, defaultdict
from datetime import date, datetime, timezone
from pathlib import Path

import ee
import netCDF4 as nc
import numpy as np

from gee_fetch import sensor_collection, TILE_CLOUD_PROP
from he_labels_targets import country

REPO = Path(__file__).resolve().parent.parent
MARS_SENSOR = {"S2A": "sentinel2", "S2B": "sentinel2", "S2C": "sentinel2", "LC08": "landsat_89", "LC09": "landsat_89"}
HE_SENSOR = {"S2": "sentinel2", "L8": "landsat_89", "L5": "landsat_45"}
HE_PAT = re.compile(r"(pos|neg)_labeller_\d/(\w+?)_(-?[\d.]+)Ex(-?[\d.]+)N_(\d{8})_")
LABEL_RE = re.compile(r"\b(plume|no plume)(?: (\d+) kg/h)?")
DATE_RE = re.compile(r"(\d{4}-\d{2}-\d{2})")
TIER_NAMES = {1: "Frequent emitters", 2: "Moderate emitters", 6: "Negative examples (sites with no plumes)"}
CLOUD_THRESH = 0.5


def dkm(lat0, lon0, lat1, lon1):
    """(north-south, east-west) km between two points."""
    return abs(lat1 - lat0) * 111.0, abs(lon1 - lon0) * 111.0 * math.cos(math.radians(lat0))


# ── Reference labels ──────────────────────────────────────────────────────────

def ref(source, instr, lat, lon, day, plume, flux=None, note="", country="", sector="", null_site=False, loc=""):
    return dict(source=source, instr=instr, lat=lat, lon=lon, date=day, plume=plume, flux=flux, note=note,
                country=country, sector=sector, null_site=null_site, loc=loc or f"{source}:{lat:.3f},{lon:.3f}")


def load_mars(path: Path) -> list:
    csv.field_size_limit(10 ** 9)
    rows, n_plume = [], Counter()
    with open(path) as f:
        for r in csv.DictReader(f):
            if (r["satellite"] in MARS_SENSOR and r["observability"] == "clear" and r["offshore"] == "False"
                    and r["sector"] != "Controlled Releases"):
                rows.append(r)
                n_plume[r["id_location"]] += r["isplume"] == "True"
    out = []
    for r in rows:
        p = r["isplume"] == "True"
        f = float(r["ch4_fluxrate"] or 0) if p else None
        out.append(ref("mars", MARS_SENSOR[r["satellite"]], float(r["lat"]), float(r["lon"]), r["tile_date"][:10],
                       p, round(f) if f else None, f"MARS {r['location_name']}", r["country"], r["sector"],
                       n_plume[r["id_location"]] == 0, f"mars:{r['id_location']}"))
    return out


def load_he_l5(path: Path) -> list:
    out = []
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            q = r["Q (kg/hr)"].strip()
            d = datetime.strptime(r["Datetime"].strip(), "%m/%d/%Y").date().isoformat()
            out.append(ref("he2024", "landsat_45", float(r["Latitude"]), float(r["Longitude"]), d, True,
                           round(float(q)) if q else None, "He et al. 2024 L5 detection", "Turkmenistan",
                           "Oil and Gas"))
    return out


def load_he_labels(path: Path) -> list:
    labs = defaultdict(set)
    for line in path.read_text().splitlines():
        m = HE_PAT.search(line)
        if m and m[2] in HE_SENSOR:
            labs[(HE_SENSOR[m[2]], float(m[4]), float(m[3]), f"{m[5][:4]}-{m[5][4:6]}-{m[5][6:]}")].add(m[1])
    from he_labels_targets import country
    return [ref("he2024_labels", k[0], k[1], k[2], k[3], v == {"pos"}, None,
                f"He et al. 2024 labelled site {k[1]:.3f}, {k[2]:.3f}", country(k[1], k[2]), "Oil and Gas")
            for k, v in labs.items() if len(v) == 1]


def load_target_file(path: Path, source: str, country="", sector="") -> list:
    """Labelled rows of a target list (instr lat lon -1 # date | label ...)."""
    out = []
    for line in path.read_text().splitlines():
        body, _, note = line.partition("#")
        p = body.split()
        m, lab = DATE_RE.search(note), LABEL_RE.search(note.partition("|")[2])
        if len(p) < 4 or not m or not lab or "in release window" in note:
            continue
        out.append(ref(source, p[0], float(p[1]), float(p[2]), m[1], lab[1] == "plume",
                       int(lab[2]) if lab[2] else None, note.partition("|")[2].strip()[:120], country, sector))
    return out


class RefIndex:
    """Spatial lookup of reference labels (0.05 deg buckets)."""

    def __init__(self, refs: list):
        self.b = defaultdict(list)
        for r in refs:
            self.b[(round(r["lat"] / 0.05), round(r["lon"] / 0.05))].append(r)

    def near(self, lat, lon, half_km):
        out = []
        for i in range(-1, 2):
            for j in range(-1, 2):
                for r in self.b.get((round(lat / 0.05) + i, round(lon / 0.05) + j), []):
                    ns, ew = dkm(lat, lon, r["lat"], r["lon"])
                    if ns < half_km and ew < half_km:
                        out.append(r)
        return out

    def chip_labels(self, lat, lon, half_km, center_km) -> dict:
        """(instr, date) -> dict(plume, flux, sources, note)."""
        by = defaultdict(list)
        for r in self.near(lat, lon, half_km):
            by[(r["instr"], r["date"])].append(r)
        out = {}
        for k, rs in by.items():
            pl = [r for r in rs if r["plume"]]
            if pl:
                fl = [r["flux"] for r in pl if r["flux"]]
                out[k] = dict(plume=True, flux=max(fl) if fl else None,
                              sources=sorted({r["source"] for r in pl}), note=pl[0]["note"])
            elif any(math.hypot(*dkm(lat, lon, r["lat"], r["lon"])) < center_km for r in rs):
                out[k] = dict(plume=False, flux=None, sources=sorted({r["source"] for r in rs}), note=rs[0]["note"])
        return out


# ── PI list ───────────────────────────────────────────────────────────────────

def load_pi(path: Path) -> list:
    sites, header = [], None
    skip = ("─", "(", "NOTE", "Format", "Tiers", "Each", "BENCH", "200", "where", "acquisitions", "preference",
            "T4 ", "the highest", "positive yet", "but shows")
    for line in path.read_text().splitlines():
        s = line.strip()
        if s.startswith("#"):
            t = s.lstrip("#").strip()
            if t and not t.startswith(skip) and not re.match(r"^\d+ —", t):
                header = t
            continue
        body, _, note = s.partition("#")
        p = body.split()
        m = DATE_RE.search(note)
        if len(p) < 4 or not header or not (m or "TBD" in note):
            continue
        lat, lon = float(p[1]), float(p[2])
        site = next((x for x in sites if x["header"] == header and abs(x["lat"] - lat) < 1e-3
                     and abs(x["lon"] - lon) < 1e-3), None)
        if site is None:
            sites.append(site := dict(header=header, lat=lat, lon=lon, scenes=[]))
        site["scenes"].append((p[0], m[1] if m else None))     # None: "TBD" in the PI's list
    return sites


def clearest_date(instr: str, lat: float, lon: float, year: int, project: str) -> str:
    """Least cloudy June-September acquisition of that year over the point (for TBD PI scenes)."""
    import ee
    from gee_fetch import sensor_collection, TILE_CLOUD_PROP
    if not getattr(clearest_date, "ready", False):
        ee.Initialize(project=project)
        clearest_date.ready = True
    col = (sensor_collection(instr, ee.Geometry.Point([lon, lat]))
           .filterDate(f"{year}-06-01", f"{year}-10-01").sort(TILE_CLOUD_PROP[instr]))
    t = col.first().get("system:time_start").getInfo()
    return datetime.fromtimestamp(t / 1000, tz=timezone.utc).date().isoformat()


def nearest(cands: list, target: str):
    t = date.fromisoformat(target)
    return min(cands, key=lambda d: abs((date.fromisoformat(d) - t).days)) if cands else None


def spread(items: list, k: int) -> list:
    if k <= 0:
        return []
    if len(items) <= k:
        return items
    return [items[round(i * (len(items) - 1) / (k - 1))] for i in range(k)] if k > 1 else [items[len(items) // 2]]


# ── targets ───────────────────────────────────────────────────────────────────

def cmd_targets(args):
    D = args.data / "existing_studies"
    refs = (load_mars(D / "mars_s2l/meta/validated_images_all.csv")
            + load_he_l5(D / "he2024/meta/L5_detections.csv")
            + load_he_labels(D / "he2024/meta/augmented_labelled_data_filelist.txt")
            + load_target_file(D / "irakulis-loitxate2022/targets/irakulis_targets.txt", "irakulis2022",
                               "Turkmenistan", "Oil and Gas")
            + load_target_file(D / "varon2021/targets/varon_targets.txt", "varon2021", sector="Oil and Gas")
            + load_target_file(D / "controlled_releases/targets/release_targets.txt", "releases",
                               "United States of America", "Controlled Releases"))
    idx = RefIndex(refs)
    print(f"reference labels: {dict(Counter(r['source'] for r in refs))}")

    # precise known emitter positions (no TROPOMI-scale or PI rows)
    known = []
    with open(D / "reference_emitters/emitter_locations.csv") as f:
        for r in csv.DictReader(f):
            if r["source"] not in ("pi_list", "schuit2023_tropomi", "ch4net2024") and r["n_plume_dates"] not in ("", "0"):
                known.append((float(r["lat"]), float(r["lon"]), r["source"]))

    def known_emitter(lat, lon):
        return sorted({s for a, b, s in known if max(dkm(lat, lon, a, b)) < args.half_km})

    sites, used_pi = [], []
    # 1) the PI's sites
    for s in load_pi(args.pi_list):
        labs = idx.chip_labels(s["lat"], s["lon"], args.half_km, args.center_km)
        used, scenes = set(), []
        for instr, his in s["scenes"]:
            cands = [d for (i, d) in labs if i == instr and (i, d) not in used]
            if his is None:     # TBD: a labelled plume date from the middle of the record, else no plume
                pl = sorted(d for d in cands if labs[(instr, d)]["plume"]) or sorted(cands)
                d = pl[len(pl) // 2] if pl else None
                if d is None:
                    his = clearest_date(instr, s["lat"], s["lon"], args.tbd_year[instr], args.project)
                    scenes.append(dict(instr=instr, date=his, expected="", flux=None, sources=[], note="",
                                       pi_date="TBD"))
                    continue
            else:
                d = nearest(cands, his)
            if d is not None and (his is None or abs((date.fromisoformat(d) - date.fromisoformat(his)).days)
                                  <= args.max_shift_days):
                used.add((instr, d))
                l = labs[(instr, d)]
                scenes.append(dict(instr=instr, date=d, expected="plume" if l["plume"] else "no plume",
                                   flux=l["flux"], sources=l["sources"], note=l["note"], pi_date=his or "TBD"))
            else:
                scenes.append(dict(instr=instr, date=his, expected="", flux=None, sources=[], note="", pi_date=his))
        # a site with labelled plumes gets at least one plume scene: swap the scene whose
        # nearest unused plume date (same sensor) is closest in time
        if not any(sc["expected"] == "plume" for sc in scenes) and any(v["plume"] for v in labs.values()):
            best = None
            for k, sc in enumerate(scenes):
                pl = [d for (i, d), v in labs.items() if i == sc["instr"] and v["plume"] and (i, d) not in used]
                d = nearest(pl, sc["pi_date"] if sc["pi_date"] not in ("TBD", "") else sc["date"])
                if d is not None:
                    gap = abs((date.fromisoformat(d) - date.fromisoformat(sc["date"])).days)
                    if best is None or gap < best[0]:
                        best = (gap, k, d)
            if best:
                _, k, d = best
                sc, l = scenes[k], labs[(scenes[k]["instr"], d)]
                used.discard((sc["instr"], sc["date"]))
                used.add((sc["instr"], d))
                scenes[k] = dict(sc, date=d, expected="plume", flux=l["flux"], sources=l["sources"], note=l["note"])
        em = known_emitter(s["lat"], s["lon"])
        sites.append(dict(kind="pi", name=s["header"], lat=s["lat"], lon=s["lon"], tier=None, scenes=scenes,
                          known_emitter=em or sorted({x for v in labs.values() if v["plume"] for x in v["sources"]})))
        used_pi.append((s["lat"], s["lon"]))

    # 2) further sites from reference labels
    locs = defaultdict(list)
    for r in refs:
        locs[r["loc"]].append(r)
    cands = []
    for loc, rs in sorted(locs.items(), key=lambda kv: -sum(r["plume"] for r in kv[1])):
        lat, lon = rs[0]["lat"], rs[0]["lon"]
        if any(max(dkm(lat, lon, a, b)) < 2 * args.half_km for a, b in used_pi):
            continue
        if any(max(dkm(lat, lon, c["lat"], c["lon"])) < 2 * args.half_km for c in cands):
            continue
        labs = idx.chip_labels(lat, lon, args.half_km, args.center_km)
        n_p = sum(v["plume"] for v in labs.values())
        n = len(labs)
        if n < args.k_site:
            continue
        srcs = {x for v in labs.values() for x in v["sources"]}
        r0 = next((r for r in rs if r["country"]), rs[0])
        tier = (1 if n_p >= 3 and n_p / n >= args.frequent_frac else 2 if n_p >= 1
                else 6 if all(r["null_site"] for r in rs if r["source"] == "mars") and rs[0]["source"] == "mars" else None)
        if tier is None or (tier in (1, 2) and not known_emitter(lat, lon)):
            continue
        cands.append(dict(lat=lat, lon=lon, labs=labs, n_plume=n_p, n=n, sources=srcs, tier=tier,
                          country=r0["country"] or "unknown", sector=r0["sector"], name=rs[0]["note"]))

    rng = random.Random(args.seed)
    quota = {1: args.n_frequent, 2: args.n_moderate, 6: args.n_negative}
    for tier in (1, 2, 6):
        pool = [c for c in cands if c["tier"] == tier]
        rng.shuffle(pool)
        pool.sort(key=lambda c: (-len(c["sources"]), -c["n"]))
        by_c = defaultdict(list)
        for c in pool:
            by_c[c["country"]].append(c)
        order = sorted(by_c, key=lambda k: -len(by_c[k]))
        picked = []
        while len(picked) < quota[tier] and any(by_c.values()):
            for k in order:
                if by_c[k] and len(picked) < quota[tier]:
                    picked.append(by_c[k].pop(0))
        for c in picked:
            labs = c["labs"]
            sensors = sorted({i for i, _ in labs}, key=lambda i: (i != "sentinel2", i))
            chosen = []
            want_plume = args.k_site - 1 if tier in (1, 2) else 0
            for want, k in ((True, want_plume), (False, args.k_site - want_plume)):
                pool_d = sorted(((i, d) for (i, d), v in labs.items() if v["plume"] == want),
                                key=lambda x: (x[1], x[0]))
                # one per sensor first (Landsat if there is any), then spread over the years
                first = [next(x for x in pool_d if x[0] == s) for s in sensors[1:] if any(x[0] == s for x in pool_d)][:1]
                rest = [x for x in pool_d if x not in first]
                chosen += first[:k] + spread(rest, k - len(first[:k]))
            scenes = [dict(instr=i, date=d, expected="plume" if labs[(i, d)]["plume"] else "no plume",
                           flux=labs[(i, d)]["flux"], sources=labs[(i, d)]["sources"], note=labs[(i, d)]["note"],
                           pi_date="") for i, d in sorted(chosen, key=lambda x: (x[1], x[0]))]
            sites.append(dict(kind="extra", tier=tier, lat=c["lat"], lon=c["lon"], scenes=scenes,
                              name=f"{c['name']} ({c['country']}, {c['sector']}; {c['n_plume']} plume / "
                                   f"{c['n']} labelled dates; {', '.join(sorted(c['sources']))})",
                              known_emitter=sorted(c["sources"]) if tier != 6 else []))

    args.out.mkdir(parents=True, exist_ok=True)
    lines = ["# Calibration v2 targets (build_calibration_v2.py); gee_fetch format", ""]
    for k, s in enumerate(sites):
        tag = "negative example" if s["tier"] == 6 else ""
        lines.append(f"# v2site{k:03d} {s['name'][:150]} {tag}")
        for sc in s["scenes"]:
            lab = (f"ref {sc['expected']}" + (f" {sc['flux']} kg/h" if sc["flux"] else "")) if sc["expected"] else "unlabelled"
            lines.append(f"{sc['instr']:11s} {s['lat']:9.4f} {s['lon']:9.4f} {-1:5d}    # {sc['date']} | {lab}")
        lines.append("")
    (args.out / "targets.txt").write_text("\n".join(lines) + "\n")
    (args.out / "targets.json").write_text(json.dumps(sites, indent=1))
    n = Counter(sc["expected"] or "unlabelled" for s in sites for sc in s["scenes"])
    print(f"{sum(s['kind'] == 'pi' for s in sites)} PI sites, "
          + ", ".join(f"tier {t}: {sum(s['tier'] == t for s in sites)}" for t in (1, 2, 6))
          + f"; scenes {dict(n)} -> {args.out / 'targets.txt'}")


# ── finalize ──────────────────────────────────────────────────────────────────

def cmd_finalize(args):
    import numpy as np
    import netCDF4 as nc
    sites = json.loads((args.out / "targets.json").read_text())
    pulled = {}     # (instr, lat4, lon4, date) -> acq idx
    for line in (args.out / "imagery/calibration_gee.txt").read_text().splitlines():
        body, _, note = line.partition("#")
        p = body.split()
        m = DATE_RE.search(note)
        if len(p) >= 4 and m:
            pulled[(p[0], round(float(p[1]), 4), round(float(p[2]), 4), m[1])] = int(p[3])
    norm = args.out / "imagery/normalized"
    files = {}
    for f in norm.glob("*/*.nc"):
        with nc.Dataset(f) as ds:
            files[(f.parent.name, round(float(ds["clat"][0]), 4), round(float(ds["clon"][0]), 4))] = f

    def file_days(instr, lat, lon):
        f = files.get((instr, round(lat, 4), round(lon, 4)))
        if f is None:
            return None, [], None
        with nc.Dataset(f) as ds:
            days = [f"{int(y):04d}-{int(m):02d}-{int(d):02d}" for y, m, d in
                    zip(ds["year"][:], ds["month"][:], ds["day"][:])]
            cm = np.ma.filled(ds["cloud_mask"][:].astype(float), np.nan)
        cloud = [float(np.nanmean(c >= CLOUD_THRESH)) if np.isfinite(c).any() else 1.0 for c in cm]
        return f, days, cloud

    out = ["# BENCH4 Calibration Scenes v2",
           "# The PI's calibration set-up (calibration_scenes.txt) on the larger set of reference datasets;",
           "# written by data_processing/build_calibration_v2.py. acq_idx refers to",
           f"#   {norm}",
           "# Format: instrument  clat  clon  acq_idx  # date | expected | reference",
           "#   expected: plume / no plume from the reference labels in the 4 x 4 km chip; blank = no reference",
           "#   label for that date (PI site kept as he placed it).",
           "#",
           "# Part A: the PI's sites, in his order. Each of his scenes was replaced by the reference-labelled",
           "#   date nearest to it for the same sensor where the chip has one ('PI date' shows his original).",
           "# Part B: further known emitter sites in the PI's tiers:",
           "#   1 — frequent emitters, 2 — moderate emitters, 6 — negative examples (MARS sites with no plumes)",
           ""]
    hold = ["# HOLD: unlabelled scenes at known-emission sites (not served); build_calibration_v2.py",
            f"# acq_idx refers to {norm}", "# instrument  clat  clon  acq_idx  # date | site", ""]
    stats, missing, cloudy = Counter(), 0, 0
    part = None
    for s in sites:
        p = "A" if s["kind"] == "pi" else "B"
        if p != part:
            out += ["", "# ══ Part A: PI sites ══" if p == "A" else "# ══ Part B: further known emitter sites ══", ""]
            part = p
        f, days, cloud = file_days(s["scenes"][0]["instr"], s["lat"], s["lon"]) if s["scenes"] else (None, [], None)
        hdr = s["name"] if p == "A" else f"Tier {s['tier']} — {TIER_NAMES[s['tier']]}: {s['name']}"
        out.append(f"# {hdr}" + (f"  [known emitter: {', '.join(s['known_emitter'])}]" if s["known_emitter"]
                                  else "  [no known emitter in chip]" if p == "A" else ""))
        used = set()
        per_instr = {}
        for sc in s["scenes"]:
            instr = sc["instr"]
            if instr not in per_instr:
                per_instr[instr] = file_days(instr, s["lat"], s["lon"])
            f, days, cloud = per_instr[instr]
            key = (instr, round(s["lat"], 4), round(s["lon"], 4), sc["date"])
            i = pulled.get(key)
            if i is None:
                missing += 1
                out.append(f"# missing in pull: {instr} {sc['date']}")
                continue
            swapped = ""
            if cloud[i] > args.max_cloud and not sc["expected"]:
                # unlabelled date (no answer to keep): use the nearest clear acquisition in the file
                t0 = date.fromisoformat(sc["date"])
                for limit in (0.1, args.max_cloud):
                    ok = [j for j, d in enumerate(days) if cloud[j] <= limit and (instr, d) not in used]
                    if ok:
                        j = min(ok, key=lambda j: abs((date.fromisoformat(days[j]) - t0).days))
                        swapped = f"; nearest clear to {sc['date']} ({cloud[i]:.0%} cloud)"
                        sc["date"], i = days[j], j
                        break
            if cloud[i] > args.max_cloud:
                cloudy += 1
            used.add((instr, sc["date"]))
            exp = sc["expected"]
            refs = ("; ".join(sc["sources"]) + (f" {sc['flux']} kg/h" if sc["flux"] else "")) if exp else ""
            extra = f"; PI date {sc['pi_date']}" if sc["pi_date"] and sc["pi_date"] != sc["date"] else ""
            extra += swapped + (f"; cloud {cloud[i]:.0%}" if cloud[i] > args.max_cloud else "")
            out.append(f"{instr:<12s} {s['lat']:9.4f} {s['lon']:9.4f} {i:5d}    # {sc['date']} | {exp or '-'} | "
                       f"{refs or 'no reference label'}{extra}")
            stats[(p, exp or "unlabelled")] += 1
        out.append("")
        # HOLD: unlabelled clear acquisitions at known-emission sites
        if s["known_emitter"]:
            for instr, (f, days, cloud) in per_instr.items():
                if f is None:
                    continue
                labelled = {sc["date"] for sc in s["scenes"] if sc["instr"] == instr}
                free = [j for j, d in enumerate(days) if d not in labelled and cloud[j] <= args.max_cloud]
                for j in spread(free, args.hold_per_sensor):
                    hold.append(f"{instr:<12s} {s['lat']:9.4f} {s['lon']:9.4f} {j:5d}    # {days[j]} | "
                                f"{hdr[:100]}")
    Path(args.list).write_text("\n".join(out) + "\n")
    Path(args.hold).write_text("\n".join(hold) + "\n")
    print("scenes:", dict(stats), f"| over {args.max_cloud:.0%} cloud: {cloudy} | missing in pull: {missing}")
    print(f"wrote {args.list} ({sum(stats.values())} scenes) and {args.hold} "
          f"({sum(1 for l in hold if l and not l.startswith('#'))} scenes)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("targets")
    t.add_argument("--data", type=Path, default=Path("/home/disk/hermes00/hikarim/MethaneBench/data"))
    t.add_argument("--pi-list", type=Path, default=REPO / "calibration_scenes.txt")
    t.add_argument("--out", type=Path, required=True)
    t.add_argument("--half-km", default=2.0, type=float, help="chip half-width (default: 2.0, as gee_fetch.py)")
    t.add_argument("--center-km", default=1.0, type=float)
    t.add_argument("--max-shift-days", default=3 * 365, type=int,
                   help="replace a PI date only with a labelled date this close (default: 3 years)")
    t.add_argument("--k-site", default=3, type=int, help="scenes per further site (default: 3)")
    t.add_argument("--frequent-frac", default=0.3, type=float)
    t.add_argument("--n-frequent", default=8, type=int)
    t.add_argument("--n-moderate", default=6, type=int)
    t.add_argument("--n-negative", default=6, type=int)
    t.add_argument("--seed", default=0, type=int)
    t.add_argument("--project", default="buyouts-432422")
    f = sub.add_parser("finalize")
    f.add_argument("--out", type=Path, required=True)
    f.add_argument("--list", default=REPO / "calibration_scenes_v2.txt", type=Path)
    f.add_argument("--hold", default=REPO / "hold_scenes_v2.txt", type=Path)
    f.add_argument("--max-cloud", default=0.5, type=float, help="flag scenes above this cloud fraction (app default)")
    f.add_argument("--hold-per-sensor", default=2, type=int)
    args = ap.parse_args()
    args.tbd_year = {"sentinel2": 2023, "landsat_89": 2023, "landsat_45": 2010}   # TBD scenes with no label
    (cmd_targets if args.cmd == "targets" else cmd_finalize)(args)


if __name__ == "__main__":
    main()
