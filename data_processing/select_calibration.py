#!/usr/bin/env python
"""
Pick calibration scenes with known answers from one or more reference pulls
(gee_fetch.py output folders), in four tiers:

    obvious       reference plume with flux >= --obvious-kgh (default 10,000 kg/h)
    harder        reference plume with flux <= --harder-kgh  (default 2,000 kg/h, near the
                  Sentinel-2/Landsat detection limit)
    rate unknown  reference plume with no flux estimate (Irakulis, He hand labels, Varon)
    no plume  reference no-plume date; half at emitter sites, half at sites with
              no reference plumes (where a source has none, all at emitter sites)

Sources are read from each scene's site header and reference label:

    mars       MARS-S2L (UNEP IMEO analyst label per image), mars_targets.py
    releases   Stanford controlled releases, MARS-labelled, release_targets.py
               (no-plume dates inside a release window are skipped: release state unknown)
    varon2021  Varon et al. 2021 dated detections and reference scenes
    he2024     He et al. 2024 Landsat 5 detections, he_targets.py
    he2024_labels  He et al. 2024 hand-labelled training scenes, he_labels_targets.py
    irakulis2022   Irakulis-Loitxate et al. 2022, digitized Fig. S7, irakulis_targets.py
    (any other source whose site header starts with its own tag is picked up the same way)

Each tier is split evenly across the sources that have candidates for it; a
source short of its share passes the rest on to the others. Within a source:
--per-location scenes per location (default 1), countries taken in turn, about --landsat-frac Landsat
(made up from the other sensor when one runs out), chips with more than
--max-cloud cloudy pixels skipped. Plumes between --harder-kgh and --obvious-kgh are not used. Scenes are drawn at random
(--seed) from the reference labels and chip cloud mask only; the Methane/dR
layers are not used. Order served: obvious first, then the other tiers
shuffled together.

The app reads one imagery folder, so --link-dir collects the chosen files from
every pull as symlinks (<link-dir>/<sensor>/<file>) and writes the list there;
acq_idx refers to those files. A file name used by two pulls is an error.

Output, in the calibration list format with the expected answer in the comment
("# date | expected | why"):

    <link-dir>/calibration_ref.txt     the list
    <link-dir>/calibration_ref.csv     one row per scene (tier, source, label, flux, file)

Usage:
    pixi run python data_processing/select_calibration.py $DATA/mars_s2l/imagery_full \\
        $DATA/controlled_releases/imagery $DATA/varon2021/imagery --link-dir $DATA/imagery_ref
"""

import argparse, csv, math, random, re
from collections import defaultdict
from pathlib import Path

import numpy as np
import netCDF4 as nc

CLOUD_THRESH = 0.5   # cloud_mask value counted as cloudy (as app.py)
SITE_RE = re.compile(r"^(\S+) (.+?) \(([^,]+), ([^,;)]+)")
LABEL_RE = re.compile(r"\b(plume|no plume)(?: (\d+) kg/h)?")
SOURCE_TAG = {"MARS": "mars", "Varon": "varon2021", "He": "he2024", "HeLab": "he2024_labels", "Irakulis": "irakulis2022"}
TIERS = ("obvious", "harder", "rate unknown", "no plume")


def parse(pull: Path) -> list:
    rows = []
    for line in (pull / "calibration_gee.txt").read_text().splitlines():
        body, _, note = line.partition("#")
        p = body.split()
        if len(p) < 4:
            continue
        date, _, group, site, ref = (note.split(" | ", 4) + [""] * 5)[:5]
        m = SITE_RE.match(site.strip())
        ref = ref.strip().removeprefix("ref: ")
        lab = LABEL_RE.search(ref)
        if not m or not lab or "in release window" in ref:
            continue
        tag, name, country, sector = m.groups()
        source = "releases" if sector.strip() == "Controlled Releases" else SOURCE_TAG.get(tag, tag.lower())
        rows.append(dict(pull=pull, instr=p[0], clat=float(p[1]), clon=float(p[2]), acq=int(p[3]),
                         date=date.strip(), source=source, site=name, country=country.strip(),
                         sector=sector.strip(), null_site=group.strip() == "null site",
                         plume=lab[1] == "plume", flux=int(lab[2]) if lab[2] else None, ref=ref))
    return rows


def chip_file(r: dict, cache={}) -> Path:
    key = (r["pull"], r["instr"], r["clat"], r["clon"])
    if key not in cache:
        d = r["pull"] / "normalized" / r["instr"]
        f = next((x for x in d.glob(f"*_channel_{r['clat']:g}_{r['clon']:g}.nc")), None)
        if f is None:
            for x in d.glob("*.nc"):
                with nc.Dataset(x) as ds:
                    if abs(float(ds["clat"][0]) - r["clat"]) < 1e-3 and abs(float(ds["clon"][0]) - r["clon"]) < 1e-3:
                        f = x
                        break
        cache[key] = f
    return cache[key]


def cloud_frac(r: dict) -> float:
    with nc.Dataset(chip_file(r)) as ds:
        cm = np.ma.filled(ds["cloud_mask"][r["acq"]].astype(float), np.nan)
    return float(np.mean(cm >= CLOUD_THRESH))


PER_LOC = 1   # set from --per-location


def loc_key(r: dict, used: set = frozenset()) -> tuple:
    """Location key; with PER_LOC > 1 the first free slot at that location."""
    base = round(r["clat"], 2), round(r["clon"], 2)
    return next((base + (i,) for i in range(PER_LOC) if base + (i,) not in used), base + (PER_LOC - 1,))


def draw(pool: list, n: int, landsat_frac: float, max_cloud: float, rng, used: set) -> list:
    """Up to n scenes, one per location, countries in turn, ~landsat_frac Landsat."""
    by = {g: defaultdict(list) for g in ("sentinel2", "landsat")}
    for r in pool:
        by["landsat" if r["instr"].startswith("landsat") else "sentinel2"][r["country"]].append(r)
    for g in by.values():
        for v in g.values():
            rng.shuffle(v)
    order = {g: rng.sample(sorted(v), len(v)) for g, v in by.items()}

    def take(g: str, k: int) -> list:
        out = []
        while len(out) < k and any(by[g].values()):
            for c in order[g]:
                if len(out) >= k:
                    break
                while by[g][c]:
                    r = by[g][c].pop()
                    key = loc_key(r, used)
                    if key in used or cloud_frac(r) > max_cloud:
                        continue
                    out.append(r); used.add(key)
                    break
        return out

    n_l = round(n * landsat_frac)
    out = take("sentinel2", n - n_l) + take("landsat", n_l)
    for g in ("sentinel2", "landsat"):          # make up a shortfall from either sensor
        out += take(g, n - len(out))
    return out


def draw_sources(pools: dict, n: int, args, rng, used: set) -> list:
    """n scenes split evenly over sources; a short source passes its share on."""
    out, left = [], {s: p for s, p in sorted(pools.items()) if p}
    while len(out) < n and left:
        share = math.ceil((n - len(out)) / len(left))
        for s in list(left):
            got = draw(left[s], min(share, n - len(out)), args.landsat_frac, args.max_cloud, rng, used)
            out += got
            left[s] = [r for r in left[s] if r not in got]
            if len(got) < share or not left[s]:
                del left[s]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pulls", type=Path, nargs="+", help="gee_fetch.py output folders (calibration_gee.txt + normalized/)")
    ap.add_argument("--link-dir", type=Path, required=True, help="combined imagery folder to write (symlinks + list)")
    ap.add_argument("--n", default=15, type=int, help="scenes per tier (default: 15)")
    ap.add_argument("--obvious-kgh", default=10000, type=int)
    ap.add_argument("--harder-kgh", default=2000, type=int)
    ap.add_argument("--landsat-frac", default=1 / 3, type=float)
    ap.add_argument("--max-cloud", default=0.1, type=float, help="max cloudy fraction of the chip (default: 0.1)")
    ap.add_argument("--per-location", default=1, type=int,
                    help="max scenes per location in a tier (default: 1)")
    ap.add_argument("--seed", default=0, type=int)
    args = ap.parse_args()
    global PER_LOC
    PER_LOC = args.per_location
    rng = random.Random(args.seed)
    rows = [r for p in args.pulls for r in parse(p)]
    for r in rows:
        if chip_file(r) is None:
            raise SystemExit(f"no file for {r['instr']} {r['clat']} {r['clon']} in {r['pull']}")

    def pools(cond) -> dict:
        out = defaultdict(list)
        for r in rows:
            if cond(r):
                out[r["source"]].append(r)
        return out

    tiers = {}
    tiers["obvious"] = draw_sources(pools(lambda r: r["plume"] and r["flux"] and r["flux"] >= args.obvious_kgh),
                                    args.n, args, rng, set())
    tiers["harder"] = draw_sources(pools(lambda r: r["plume"] and r["flux"] and r["flux"] <= args.harder_kgh),
                                   args.n, args, rng, set())
    used = set()
    neg = pools(lambda r: not r["plume"])
    nulls = draw_sources({s: [r for r in p if r["null_site"]] for s, p in neg.items()},
                         args.n // 2, args, rng, used)
    emit = draw_sources({s: [r for r in p if not r["null_site"]] for s, p in neg.items()},
                        args.n - len(nulls), args, rng, used)
    tiers["no plume"] = emit + nulls
    tiers["rate unknown"] = draw_sources(pools(lambda r: r["plume"] and r["flux"] is None), args.n, args, rng, set())

    rest = [(t, r) for t in ("harder", "rate unknown", "no plume") for r in tiers[t]]
    rng.shuffle(rest)
    order = [("obvious", r) for r in tiers["obvious"]] + rest

    # Combined imagery folder
    linked = {}
    for _, r in order:
        src = chip_file(r).resolve()
        dst = args.link_dir / r["instr"] / src.name
        if linked.setdefault(dst, src) != src:
            raise SystemExit(f"file name clash: {dst.name} in {linked[dst]} and {src}")
    for dst, src in linked.items():
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.is_symlink() or dst.exists():
            if dst.resolve() != src:
                raise SystemExit(f"{dst} exists and points elsewhere ({dst.resolve()})")
            continue
        dst.symlink_to(src)

    srcs = sorted({r["source"] for _, r in order})
    lines = ["# Calibration scenes with known answers from reference datasets.",
             "# Sources: " + ", ".join(srcs) + " (MARS-S2L CC BY-NC-SA 4.0; see calibration_ref.csv per scene).",
             f"# Written by select_calibration.py (seed {args.seed}) from: " + ", ".join(str(p) for p in args.pulls),
             f"# Tiers: obvious = plume >= {args.obvious_kgh} kg/h; harder = plume <= {args.harder_kgh} kg/h; "
             "rate unknown = reference plume with no flux; no plume = reference no-plume date.",
             "# Served obvious first, then harder, rate unknown and no plume shuffled together; acq_idx refers to this folder.",
             "# instrument  clat  clon  acq_idx  # date | expected | why"]
    table = []
    for tier, r in order:
        why = (f"rate unknown: {r['source']} plume, no flux estimate" if r["plume"] and r["flux"] is None else
               f"{tier}: {r['source']} plume {r['flux'] / 1000:.1f} t/h" if r["plume"] else
               f"no plume: {r['source']} no-plume date at "
               f"{'a site with no reference plumes' if r['null_site'] else 'an emitter site'}")
        lines.append(f"{r['instr']:<12s} {r['clat']:9.4f} {r['clon']:9.4f} {r['acq']:5d}    # {r['date']} | "
                     f"{'plume' if r['plume'] else 'no plume'} | {why}; {r['site']} ({r['country']}, {r['sector']})")
        table.append(dict(tier=tier, source=r["source"], instrument=r["instr"], date=r["date"],
                          expected="plume" if r["plume"] else "no plume", flux_kgh=r["flux"] or "",
                          site=r["site"], country=r["country"], sector=r["sector"], null_site=r["null_site"],
                          clat=r["clat"], clon=r["clon"], acq_idx=r["acq"], file=chip_file(r).name,
                          pull=str(r["pull"]), reference=r["ref"]))
    (args.link_dir / "calibration_ref.txt").write_text("\n".join(lines) + "\n")
    with open(args.link_dir / "calibration_ref.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)

    print(f"candidates: " + ", ".join(f"{s} {sum(r['source'] == s for r in rows)}"
                                       for s in sorted({r['source'] for r in rows})))
    print(f"{'tier':12s} {'n':>3s}  " + "  ".join(f"{s:>9s}" for s in srcs) + "   S2  Landsat  countries")
    for t in TIERS:
        v = tiers[t]
        print(f"{t:12s} {len(v):3d}  " + "  ".join(f"{sum(r['source'] == s for r in v):9d}" for s in srcs)
              + f"  {sum(r['instr'] == 'sentinel2' for r in v):3d}  {sum(r['instr'] != 'sentinel2' for r in v):7d}"
              + f"  {len({r['country'] for r in v}):9d}")
    print(f"wrote {args.link_dir / 'calibration_ref.txt'} ({len(linked)} files linked)")


if __name__ == "__main__":
    main()
