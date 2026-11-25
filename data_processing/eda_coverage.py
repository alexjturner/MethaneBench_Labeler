#!/usr/bin/env python
"""
How the served scenes (calibration + main labelling list) compare with every scene the lists could
have used (lists/pool.csv from build_lists.py): one figure, dark = served, light = available but
not used (mostly dropped by the 15 % country cap and the per-site limit).

    (a) scenes by country                  (b) plume emission rate by country (one dot per scene)
    (c) emission rate distribution         (d) emission sector       (e) reference source
    (f) sensor                             (g) reference answer      (h) year

Outputs (default <out>: /home/disk/hermes00/hikarim/MethaneBench_Labeler/plots/eda_coverage)
    <out>/eda_coverage.png, <out>/eda_coverage.csv (the counts behind every panel), <out>/provenance.json

Usage:
    pixi run python data_processing/eda_coverage.py
"""

import argparse, csv, json, subprocess
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
PLOTS = Path("/home/disk/hermes00/hikarim/MethaneBench_Labeler/plots/eda_coverage")

SURFACE, INK, INK2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
IN, OUT = "#1c5cab", "#b7d3f6"          # one hue: dark = served, light = available, not used
SENSOR = {"sentinel2": "Sentinel-2", "landsat_89": "Landsat 8/9", "landsat_45": "Landsat 4/5"}
SOURCE = {"mars": "MARS-S2L", "he2024": "He 2024 (L5)", "he2024_labels": "He 2024 labels",
          "carbonmapper": "Carbon Mapper", "releases": "Controlled releases", "irakulis2022": "Irakulis 2022",
          "varon2021": "Varon 2021", "": "None (PI site)"}
SHORT = {"United States of America": "United States",
         "unknown": "Unknown (open sea)"}


def style(ax, title):
    ax.set_facecolor(SURFACE)
    ax.set_title(title, loc="left", fontsize=10.5, color=INK, pad=6)
    for k, s in ax.spines.items():
        s.set_visible(k in ("left", "bottom"))
        s.set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8.5, length=0)


def stacked_barh(ax, cats, n_in, n_out, title, label_fmt="{i:,} / {t:,}"):
    y = np.arange(len(cats))
    ax.barh(y, n_in, color=IN, height=0.72, edgecolor=SURFACE, linewidth=1)
    ax.barh(y, n_out, left=n_in, color=OUT, height=0.72, edgecolor=SURFACE, linewidth=1)
    tot = np.add(n_in, n_out)
    for yi, i, t in zip(y, n_in, tot):
        ax.text(t + tot.max() * 0.015, yi, label_fmt.format(i=i, t=t), va="center", fontsize=7.5, color=INK2)
    ax.set_yticks(y, cats)
    ax.invert_yaxis()
    ax.set_xlim(0, tot.max() * 1.32)
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    style(ax, title)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pool", type=Path, default=REPO / "lists/pool.csv")
    ap.add_argument("--out", type=Path, default=PLOTS)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    rows = list(csv.DictReader(open(args.pool)))
    for r in rows:
        r["served"] = r["list"] in ("labelling", "calibration")
        r["country"] = SHORT.get(r["country"], r["country"])
        r["flux"] = float(r["flux"]) if r["flux"] else None
    n_cal = sum(r["list"] == "calibration" for r in rows)
    n_lab = sum(r["list"] == "labelling" for r in rows)
    table = []          # (panel, category, served, not served)

    def counts(key, order=None, multi=False):
        c_in, c_out = Counter(), Counter()
        for r in rows:
            for k in (key(r) if multi else [key(r)]):
                (c_in if r["served"] else c_out)[k] += 1
        cats = order or sorted(set(c_in) | set(c_out), key=lambda k: -(c_in[k] + c_out[k]))
        return cats, [c_in[k] for k in cats], [c_out[k] for k in cats]

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})

    fig = plt.figure(figsize=(17, 11.5), facecolor=SURFACE)
    gs = fig.add_gridspec(3, 4, width_ratios=[1.15, 1.15, 1, 1], hspace=0.42, wspace=0.42,
                          left=0.08, right=0.985, top=0.9, bottom=0.06)

    # (a) country
    ax = fig.add_subplot(gs[:, 0])
    cats, a, b = counts(lambda r: r["country"])
    if "Unknown (open sea)" in cats:        # keep "unknown" last
        i = cats.index("Unknown (open sea)")
        cats, a, b = cats[:i] + cats[i + 1:] + [cats[i]], a[:i] + a[i + 1:] + [a[i]], b[:i] + b[i + 1:] + [b[i]]
    countries = cats
    stacked_barh(ax, cats, a, b, "(a) Scenes by country  (served / available)")
    ax.set_xlabel("Scenes", color=INK2, fontsize=9)
    table += [("country", c, i, o) for c, i, o in zip(cats, a, b)]

    # (b) emission rate by country: one dot per plume scene with a rate
    ax = fig.add_subplot(gs[:, 1], sharey=ax)
    rng = np.random.default_rng(0)
    yi = {c: k for k, c in enumerate(countries)}
    for served, col, off, z in ((False, OUT, 0.17, 1), (True, IN, -0.17, 2)):
        pts = [(r["flux"], yi[r["country"]]) for r in rows if r["flux"] and r["served"] == served]
        if pts:
            f, y = np.array(pts).T
            ax.scatter(f, y + off + rng.uniform(-0.12, 0.12, len(y)), s=9, color=col, alpha=0.85,
                       edgecolors="none", zorder=z)
    for c in countries:                     # median of each group
        for served, off in ((True, -0.17), (False, 0.17)):
            f = [r["flux"] for r in rows if r["flux"] and r["country"] == c and r["served"] == served]
            if f:
                ax.plot([np.median(f)] * 2, [yi[c] + off - 0.2, yi[c] + off + 0.2], color=INK, lw=1.6, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(80, 4e5)
    ax.xaxis.grid(True, color=GRID, lw=0.6, which="major")
    ax.set_axisbelow(True)
    ax.tick_params(labelleft=False)
    ax.set_xlabel("Reference emission rate (kg/h, log)  —  black tick: median", color=INK2, fontsize=9)
    n_rate = sum(bool(r["flux"]) for r in rows)
    n_plume = sum(r["expected"] == "plume" for r in rows)
    style(ax, f"(b) Plume emission rate by country\n     ({n_rate:,} of {n_plume:,} plume scenes have a rate)")

    # (c) emission rate distribution
    ax = fig.add_subplot(gs[0, 2])
    bins = np.logspace(2, 5.5, 22)
    f_in = [r["flux"] for r in rows if r["flux"] and r["served"]]
    f_out = [r["flux"] for r in rows if r["flux"] and not r["served"]]
    ax.hist([f_in, f_out], bins=bins, stacked=True, color=[IN, OUT], edgecolor=SURFACE, linewidth=1)
    ax.set_xscale("log")
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("Reference emission rate (kg/h, log)", color=INK2, fontsize=9)
    ax.set_ylabel("Plume scenes", color=INK2, fontsize=9)
    style(ax, f"(c) Emission rate  (served {len(f_in):,} / {len(f_in) + len(f_out):,})")
    h, _ = np.histogram(f_in, bins)
    h2, _ = np.histogram(f_out, bins)
    table += [("rate_bin_kgh", f"{lo:.0f}-{hi:.0f}", int(i), int(o)) for lo, hi, i, o in zip(bins, bins[1:], h, h2)]

    # small panels
    small = [
        ("(d) Emission sector", "sector", lambda r: r["sector"] or "unknown", False, None),
        ("(e) Reference source  (a scene can have several)", "source",
         lambda r: [SOURCE.get(s, s) for s in (r["sources"].split(";") if r["sources"] else [""])], True, None),
        ("(f) Sensor", "sensor", lambda r: SENSOR[r["instr"]], False, None),
        ("(g) Reference answer", "answer", lambda r: r["expected"] or "no label (PI site)", False,
         ["plume", "no plume", "no label (PI site)"]),
        ("(h) Year", "year", lambda r: r["date"][:4], False, None),
    ]
    spots = [gs[0, 3], gs[1, 2], gs[1, 3], gs[2, 2], gs[2, 3]]
    for (title, name, key, multi, order), spot in zip(small, spots):
        ax = fig.add_subplot(spot)
        cats, a, b = counts(key, order, multi)
        if name == "year":
            cats = sorted(cats)
            _, a, b = counts(key, cats, multi)
            x = np.array([int(c) for c in cats])
            ax.bar(x, a, color=IN, width=0.8, edgecolor=SURFACE, linewidth=0.5)
            ax.bar(x, b, bottom=a, color=OUT, width=0.8, edgecolor=SURFACE, linewidth=0.5)
            ax.set_xticks(range(1985, 2030, 10))
            ax.set_xlim(x.min() - 1, x.max() + 1)
            ax.yaxis.grid(True, color=GRID, lw=0.6)
            ax.set_axisbelow(True)
            ax.set_ylabel("Scenes", color=INK2, fontsize=9)
            style(ax, title)
        else:
            stacked_barh(ax, cats, a, b, title)
        table += [(name, c, i, o) for c, i, o in zip(cats, a, b)]

    fig.suptitle("MethaneBench labeller: served scenes vs. everything available", x=0.08, ha="left",
                 fontsize=14, color=INK, y=0.985)
    fig.text(0.08, 0.948,
             f"{len(rows):,} usable scenes at known emitter sites and PI sites (lists/pool.csv); served: "
             f"{n_lab:,} main labelling list + {n_cal} calibration. Not used: over the 15 % country cap or the "
             f"12-per-site-and-sensor limit.", fontsize=9.5, color=INK2, ha="left")
    fig.legend(handles=[Patch(color=IN, label="Served (labelling list + calibration)"),
                        Patch(color=OUT, label="Available, not used")],
               loc="upper right", bbox_to_anchor=(0.985, 0.995), ncol=2, frameon=False, fontsize=9.5)
    fig.savefig(args.out / "eda_coverage.png", dpi=150, facecolor=SURFACE)

    with open(args.out / "eda_coverage.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["panel", "category", "served", "not_served"])
        w.writerows(table)
    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True).stdout.split("\n")
    (args.out / "provenance.json").write_text(json.dumps(dict(
        script="data_processing/eda_coverage.py", args={k: str(v) for k, v in vars(args).items()},
        inputs=[str(args.pool)], git_commit=commit, git_dirty=[d for d in dirty if d],
        summary=dict(pool=len(rows), labelling=n_lab, calibration=n_cal),
        created=datetime.now(timezone.utc).isoformat(timespec="seconds")), indent=2))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
