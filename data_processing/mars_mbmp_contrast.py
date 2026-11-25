#!/usr/bin/env python
"""
Step 1 of the MARS vs our-layer comparison: plume contrast in MARS's own methane
enhancement (MBMP) for every MethaneSET Landsat 8/9 plume.

MethaneSET (Contreras et al., Sci. Data, under review; huggingface.co/datasets/tacofoundation/methaneset)
ships, for each MARS-S2L Landsat plume, MARS's MBMP enhancement (`ch4`) and the plume mask
(`plume`) on the same 10 m, 200 x 200 chip. For each plume:

    contrast = (mean ch4 inside the mask - median ch4 outside) / robust std of ch4 outside
    (robust std = 1.4826 * median absolute deviation)

Writes <out>/mars_mbmp_contrast.csv (one row per plume: sensor, date, site, emission point,
MARS flux, mask pixels, contrast, plume polygon WKT).

Needs rasterio and pyarrow, which the project environment does not have; run with
    pixi exec -s python=3.12 -s rasterio -s pyarrow -s shapely python -I \\
        data_processing/mars_mbmp_contrast.py $DATA/contreras2026_methaneset/l89-finetune --out $DATA/contreras2026_methaneset
Step 2 is data_processing/compare_layers.py.
"""

import argparse, ast, csv, zipfile
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import rasterio
from rasterio.io import MemoryFile
from shapely import wkb, make_valid


def read(z: zipfile.ZipFile, name: str) -> np.ndarray:
    with MemoryFile(z.read(name)) as mf, mf.open() as ds:
        a = ds.read(1).astype(np.float64)
        if ds.nodata is not None:
            a[a == ds.nodata] = np.nan
    return a


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path, help="methaneset-l89-finetune folder (.tacozip files + .tacocat/)")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    meta = {r["id"]: r for r in pq.read_table(args.folder / ".tacocat/level0.parquet").to_pylist()}
    rows = []
    for zf in sorted(args.folder.glob("*.tacozip")):
        with zipfile.ZipFile(zf) as z:
            ids = sorted({n.split("/")[1] for n in z.namelist() if n.startswith("DATA/")})
            for sid in ids:
                m = meta.get(sid)
                if m is None:
                    continue
                ch4 = read(z, f"DATA/{sid}/ch4")
                mask = read(z, f"DATA/{sid}/plume") > 0.5
                out = ~mask & np.isfinite(ch4)
                inside = mask & np.isfinite(ch4)
                if inside.sum() < 5 or out.sum() < 100:
                    continue
                bg = ch4[out]
                med = np.median(bg)
                rstd = 1.4826 * np.median(np.abs(bg - med))
                g = m["plume:geometry"]
                g = make_valid(wkb.loads(ast.literal_eval(g) if isinstance(g, str) and g.startswith("b") else g))
                rows.append(dict(id=sid, sensor=m["target:sensor"], date=str(m["stac:time_start"])[:10],
                                 site=m["site:location_name"], country=m["site:country"],
                                 lat=m["emission:lat"], lon=m["emission:lon"], flux_kgh=m["detection:ch4_fluxrate"],
                                 mask_px=int(inside.sum()),
                                 mars_contrast=float((ch4[inside].mean() - med) / rstd) if rstd > 0 else float("nan"),
                                 geometry=g.wkt))
        print(f"{zf.name}: {len(rows)} plumes so far")
    args.out.mkdir(parents=True, exist_ok=True)
    with open(args.out / "mars_mbmp_contrast.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    c = np.array([r["mars_contrast"] for r in rows])
    print(f"{len(rows)} plumes -> {args.out / 'mars_mbmp_contrast.csv'}; MARS contrast median {np.nanmedian(c):.2f}, "
          f">= 2: {np.sum(c >= 2)}, < 1: {np.sum(c < 1)}")


if __name__ == "__main__":
    main()
