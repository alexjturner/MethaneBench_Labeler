"""
Country of a point, offline, from Natural Earth 1:50m country borders (public domain).

    from geo import country
    country(37.95, 58.38)   # -> "Turkmenistan"

Points inside a country's border get that country (Natural Earth ADMIN name, e.g. "United States of
America", "Iran", "Russia"). Points at sea (offshore platforms) get the country with the nearest border
point within OFFSHORE_KM; anything further out is "unknown".

Borders file (download once, ~3 MB):
    mkdir -p $DATA/natural_earth && curl -L -o $DATA/natural_earth/ne_50m_admin_0_countries.geojson \\
      https://raw.githubusercontent.com/nvkelso/natural-earth-vector/v5.1.2/geojson/ne_50m_admin_0_countries.geojson
"""

import json, math
from functools import lru_cache
from pathlib import Path

import numpy as np
from matplotlib.path import Path as MPath

BORDERS = Path("/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies/natural_earth/"
               "ne_50m_admin_0_countries.geojson")
OFFSHORE_KM = 300.0


@lru_cache(maxsize=1)
def _polygons():
    if not BORDERS.exists():
        raise SystemExit(f"country borders not found: {BORDERS} (see data_processing/geo.py for the download)")
    out = []        # (name, bbox, outer ring path, hole paths, vertices)
    for f in json.loads(BORDERS.read_text())["features"]:
        g, name = f["geometry"], f["properties"]["ADMIN"]
        polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        for rings in polys:
            outer = np.asarray(rings[0], float)
            out.append((name, (outer[:, 0].min(), outer[:, 0].max(), outer[:, 1].min(), outer[:, 1].max()),
                        MPath(outer), [MPath(np.asarray(h, float)) for h in rings[1:]], outer))
    return out


@lru_cache(maxsize=None)
def country(lat: float, lon: float) -> str:
    pt = (lon, lat)
    for name, (x0, x1, y0, y1), outer, holes, _ in _polygons():
        if x0 <= lon <= x1 and y0 <= lat <= y1 and outer.contains_point(pt) \
                and not any(h.contains_point(pt) for h in holes):
            return name
    # at sea: nearest border vertex
    dmax = OFFSHORE_KM / 111.0 + 0.5
    best, best_d = "unknown", OFFSHORE_KM
    for name, (x0, x1, y0, y1), _, _, v in _polygons():
        if x0 - dmax / max(math.cos(math.radians(lat)), 0.1) <= lon <= x1 + dmax / max(math.cos(math.radians(lat)), 0.1) \
                and y0 - dmax <= lat <= y1 + dmax:
            d = np.hypot((v[:, 1] - lat) * 111.0, (v[:, 0] - lon) * 111.0 * math.cos(math.radians(lat))).min()
            if d < best_d:
                best, best_d = name, d
    return best
