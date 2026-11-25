#!/usr/bin/env python
"""
Answer key for the calibration list, used by the labeler's training / test mode.

The first --n-train scenes of lists/calibration.txt are training (the labeller sees the
answer, the reference outline and a short explanation after each one); the rest are
the test (scored, results shown at the end only).

For each scene the key holds the expected answer (plume / no plume), the difficulty
class from build_lists.py, the reference outlines for that sensor and date (MARS-S2L
analyst outlines and He et al. 2024 hand masks, read as in review_sheet.py) in the
same chip-pixel coordinates the labeler submits polygons in ([column, row], 0..width),
and the explanation shown in training.

Reads lists/calibration.csv (written by build_lists.py, same order as calibration.txt).
Writes lists/calibration_key.json.

Usage:
    pixi run python data_processing/build_calibration_key.py --n-train 15
"""

import argparse, csv, json, math, sys
from pathlib import Path

import netCDF4 as nc

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))
from review_sheet import mars_outlines, he_outlines  # noqa: E402

SOURCE_NAMES = {"mars": "MARS-S2L (UNEP IMEO analysts)", "he2024": "He et al. 2024 (hand-labelled)",
                "he2024_labels": "He et al. 2024 (hand-labelled)", "irakulis2022": "Irakulis-Loitxate et al. 2022",
                "varon2021": "Varon et al. 2021", "releases": "a Stanford controlled release"}


def explain(r: dict) -> str:
    src = ", ".join(dict.fromkeys(SOURCE_NAMES.get(s, s) for s in r["sources"].split(";") if s))
    rate = f", about {float(r['flux']) / 1000:.1f} t/h" if r["flux"] else ""
    cloud = f"{float(r['cloud']):.0%}"
    c = r["class"]
    if c == "obvious plume":
        return (f"Plume, confirmed by {src}{rate}. The Methane layer shows a clear red patch that starts at "
                "the source and drifts downwind.")
    if c == "moderate plume":
        return (f"Plume, confirmed by {src}{rate}. It is weaker: look for an elongated red streak starting at "
                "a facility and following the wind, rather than a patch tied to a surface feature.")
    if c == "subtle plume":
        return (f"Plume, confirmed by {src}{rate}. It barely stands out from the background in the Methane "
                "layer. Plumes this faint are easy to miss; outline what you can see starting at the source.")
    if c == "rate unknown plume":
        return f"Plume, labelled by {src} (no emission rate). Compare its shape with the outline shown."
    if c == "Landsat 4/5 plume":
        return (f"Plume in an older Landsat 4/5 scene, detected by {src}{rate}. These scenes are noisier and "
                "coarser, so plumes look grainier than in Sentinel-2 or Landsat 8/9.")
    if c == "cloudy plume":
        return (f"Plume, confirmed by {src}{rate}, in a partly cloudy scene ({cloud} cloud). Clouds and their "
                "shadows make strong red and blue patches; the plume is the part that starts at the source.")
    if c == "cloudy no plume":
        return (f"No plume (checked by {src}); the scene is {cloud} cloud. The red and blue patches come from "
                "clouds and their shadows. Turn on Cloud overlay or check the Clouds view.")
    if c == "clean no plume":
        return f"No plume (checked by {src}). The Methane layer is flat, with no red patch at the source."
    if c == "no plume, some signal":
        return (f"No plume (checked by {src}). The faint red texture comes from the surface: it does not start "
                "at a source or line up with the wind.")
    if c == "ambiguous":
        return (f"No plume (checked by {src}). The strong red patches are not methane: dark smoke, shadows or "
                "dark ground can lower the signal the Methane layer is built from. Check the RGB view: they "
                "match dark features on the ground, not a plume drifting from a source.")
    return f"{r['expected'].capitalize()} (reference: {src})."


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", type=Path, default=REPO / "lists/calibration.csv")
    ap.add_argument("--out", type=Path, default=REPO / "lists/calibration_key.json")
    ap.add_argument("--n-train", type=int, default=15)
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.csv)))
    wanted = {(r["instr"], r["date"]) for r in rows}
    outl = {"mars": mars_outlines(wanted), "he2024": he_outlines(wanted)}
    scenes = []
    for k, r in enumerate(rows):
        with nc.Dataset(r["path"]) as ds:
            clat, clon, res = float(ds["clat"][0]), float(ds["clon"][0]), float(ds["resolution"][0])
            H, W = ds.dimensions["lat"].size, ds.dimensions["lon"].size
        refs = []
        if r["expected"] == "plume":
            for src, by in outl.items():
                for la, lo, rings in by.get((r["instr"], r["date"]), []):
                    if abs(la - clat) * 111 > 3 or abs(lo - clon) * 111 * math.cos(math.radians(clat)) > 3:
                        continue
                    for lon, lat in rings:
                        col = W / 2 + (lon - clon) * 111320 * math.cos(math.radians(clat)) / res
                        row = H / 2 - (lat - clat) * 110570 / res
                        refs.append(dict(source=src, ring=[[round(float(c), 2), round(float(q), 2)]
                                                            for c, q in zip(col, row)]))
        scenes.append(dict(index=k, phase="training" if k < args.n_train else "test",
                           instr=r["instr"], clat=float(r["lat"]), clon=float(r["lon"]), acq_idx=int(r["acq"]),
                           date=r["date"], expected=r["expected"], cls=r["class"], level=r["level"],
                           flux_kgh=float(r["flux"]) if r["flux"] else None, sources=r["sources"].split(";"),
                           width=W, height=H, outlines=refs, explanation=explain(r)))
    args.out.write_text(json.dumps(dict(n_train=args.n_train, n_total=len(scenes),
                                        built_from=str(args.csv), scenes=scenes), indent=1))
    tr = scenes[:args.n_train]
    print(f"{len(scenes)} scenes -> {args.out}: training {len(tr)} "
          f"({sum(s['expected'] == 'plume' for s in tr)} plume, {sum(s['expected'] == 'no plume' for s in tr)} no plume), "
          f"test {len(scenes) - len(tr)}; plume scenes with a reference outline: "
          f"{sum(bool(s['outlines']) for s in scenes)} of {sum(s['expected'] == 'plume' for s in scenes)}")


if __name__ == "__main__":
    main()
