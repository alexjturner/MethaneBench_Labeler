#!/usr/bin/env python
"""
Step 2 of the MARS vs our-layer comparison: is a MARS plume that is faint in our
Methane layer also faint in MARS's own enhancement?

For every MARS Landsat 8/9 plume in mars_mbmp_contrast.csv (step 1,
mars_mbmp_contrast.py) that we also pulled (a landsat_89 file of ours within 2 km
of the emission point with that acquisition date), the plume contrast in our
layer is computed exactly as on the MARS side, inside the same MARS polygon:

    contrast = (mean inside - median outside) / (1.4826 * MAD outside)

using the labeler's own Methane (z-score) layer (app._get_band_data(..., "zscore")).
The polygon is placed on our chip with a local flat projection about the chip
centre (good to a few pixels at the chip edge). Also recorded: our layer's
scene-wide offset (median z) and the cloud fraction.

Outputs
    <out>/compare_layers.csv    one row per matched plume
    <out>/compare_layers.png    our contrast vs MARS contrast
    <out>/provenance.json
    (default <out>: /home/disk/hermes00/hikarim/MethaneBench_Labeler/plots/compare_layers)

Usage:
    pixi run python data_processing/compare_layers.py
"""

import argparse, csv, json, math, os, re, subprocess, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import netCDF4 as nc

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))
DATA = Path("/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies")
PLOTS = Path("/home/disk/hermes00/hikarim/MethaneBench_Labeler/plots/compare_layers")


def rings(w: str) -> list:
    return [np.array([[float(a) for a in p.split()] for p in part.split(",")])
            for part in re.findall(r"\(\(([^()]*)\)", w)]


def contrast(v: np.ndarray, mask: np.ndarray) -> float:
    ok = np.isfinite(v)
    inside, out = mask & ok, ~mask & ok
    if inside.sum() < 5 or out.sum() < 100:
        return float("nan")
    med = np.median(v[out])
    rstd = 1.4826 * np.median(np.abs(v[out] - med))
    return float((v[inside].mean() - med) / rstd) if rstd > 0 else float("nan")


def our_side(job):
    warnings.filterwarnings("ignore")
    os.environ.setdefault("MPLCONFIGDIR", "/tmp")
    import app
    from matplotlib.path import Path as MPath
    with nc.Dataset(job["path"]) as ds:
        ch = np.ma.filled(ds["channels"][:].astype(np.float32), np.nan)
        cm = ds["cloud_mask"][:] if "cloud_mask" in ds.variables else None
        y, m, d = (ds[k][:].astype(int) for k in ("year", "month", "day"))
        clat, clon, res = float(ds["clat"][0]), float(ds["clon"][0]), float(ds["resolution"][0])
    key = app._dkey("landsat_89", clat, clon)
    app._site_cache[key] = dict(channels=ch, years=y, months=m, days=d, clat=clat, clon=clon, resolution=res,
                                instrument="landsat_89", cloud_mask=cm)
    cloud = app._cloud_fraction(cm) if cm is not None else np.zeros(len(y))
    H, W = ch.shape[1:3]
    pix = np.stack(np.mgrid[:H, :W][::-1], -1).reshape(-1, 2) + 0.5
    out = []
    for r in job["plumes"]:
        z, *_ = app._get_band_data("landsat_89", clat, clon, r["acq"], "zscore")
        mask = np.zeros(H * W, bool)
        for xy in rings(r["geometry"]):
            col = W / 2 + (xy[:, 0] - clon) * 111320 * math.cos(math.radians(clat)) / res
            row = H / 2 - (xy[:, 1] - clat) * 110570 / res
            mask |= MPath(np.c_[col, row]).contains_points(pix)
        out.append(dict(r, our_contrast=contrast(z, mask.reshape(H, W)), our_offset=float(np.nanmedian(z)),
                        cloud=float(cloud[r["acq"]]), mask_px_ours=int(mask.sum()), file=job["path"]))
    app._site_cache.pop(key, None)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mars", type=Path, default=DATA / "contreras2026_methaneset/mars_mbmp_contrast.csv")
    ap.add_argument("--out", type=Path, default=PLOTS)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    mars = list(csv.DictReader(open(args.mars)))
    files = []
    for f in sorted(DATA.glob("**/normalized/landsat_89/*.nc")):
        with nc.Dataset(f) as ds:
            days = ["%04d-%02d-%02d" % (int(a), int(b), int(c)) for a, b, c in
                    zip(ds["year"][:], ds["month"][:], ds["day"][:])]
            files.append(dict(path=str(f), lat=float(ds["clat"][0]), lon=float(ds["clon"][0]), days=days))
    jobs = defaultdict(list)
    for r in mars:
        la, lo = float(r["lat"]), float(r["lon"])
        for f in files:      # the nearest of our files that has this date
            if (r["date"] in f["days"] and abs(la - f["lat"]) * 111 < 2
                    and abs(lo - f["lon"]) * 111 * math.cos(math.radians(la)) < 2):
                jobs[f["path"]].append(dict(r, acq=f["days"].index(r["date"])))
                break
    print(f"{len(mars)} MARS Landsat plumes; {sum(map(len, jobs.values()))} on a date and place we pulled "
          f"({len(jobs)} files)")
    with ProcessPoolExecutor(args.workers) as pool:
        rows = [x for out in pool.map(our_side, [dict(path=p, plumes=v) for p, v in jobs.items()]) for x in out]

    args.out.mkdir(parents=True, exist_ok=True)
    keep = ["id", "sensor", "date", "site", "country", "lat", "lon", "flux_kgh", "mask_px", "mask_px_ours",
            "mars_contrast", "our_contrast", "our_offset", "cloud", "file"]
    with open(args.out / "compare_layers.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keep, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    a = np.array([float(r["mars_contrast"]) for r in rows])
    b = np.array([r["our_contrast"] for r in rows])
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    clear = np.array([r["cloud"] < 0.1 and abs(r["our_offset"]) <= 0.5 for r, o in zip(rows, ok) if o])
    # Spearman = Pearson on ranks (scipy is not in the project environment; no ties in continuous data)
    rank = lambda v: np.argsort(np.argsort(v)).astype(float)
    rho = float(np.corrcoef(rank(a), rank(b))[0, 1])
    summary = dict(
        n=int(ok.sum()), spearman=round(rho, 3),
        mars_median=round(float(np.median(a)), 2), ours_median=round(float(np.median(b)), 2),
        strong_in_mars_weak_in_ours=int(np.sum((a >= 2) & (b < 1))),
        strong_in_both=int(np.sum((a >= 2) & (b >= 2))),
        weak_in_both=int(np.sum((a < 1) & (b < 1))),
        weak_in_mars_strong_in_ours=int(np.sum((a < 1) & (b >= 2))),
        clear_no_offset_n=int(clear.sum()),
        clear_no_offset_strong_mars_weak_ours=int(np.sum((a >= 2) & (b < 1) & clear)),
        clear_no_offset_strong_mars=int(np.sum((a >= 2) & clear)))
    print(json.dumps(summary, indent=1))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    surface, ink, ink2, grid, s1 = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df", "#2a78d6"
    fig, ax = plt.subplots(figsize=(6.4, 5.6), facecolor=surface)
    ax.set_facecolor(surface)
    lim = (min(-1, np.percentile(np.r_[a, b], 1)), max(6, np.percentile(np.r_[a, b], 99)))
    ax.plot(lim, lim, color=ink2, lw=1, ls="--", zorder=1)
    ax.text(lim[1], lim[1], " 1:1", color=ink2, fontsize=9, va="center")
    ax.scatter(a, b, s=14, color=s1, alpha=0.6, edgecolors=surface, linewidths=0.5, zorder=2)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("Plume contrast in MARS's own enhancement (MBMP)", color=ink)
    ax.set_ylabel("Plume contrast in our Methane layer (z-score)", color=ink)
    ax.set_title(f"MARS Landsat plumes, same scene and outline (n = {summary['n']}, Spearman {rho:.2f})",
                 color=ink, fontsize=10, loc="left")
    ax.grid(color=grid, lw=0.6)
    for s in ax.spines.values():
        s.set_color(grid)
    ax.tick_params(colors=ink2)
    fig.tight_layout()
    fig.savefig(args.out / "compare_layers.png", dpi=150, facecolor=surface)

    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    (args.out / "provenance.json").write_text(json.dumps(dict(
        script="data_processing/compare_layers.py", args={k: str(v) for k, v in vars(args).items()},
        inputs=[str(args.mars)], summary=summary, git_commit=commit,
        created=datetime.now(timezone.utc).isoformat(timespec="seconds")), indent=2))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
