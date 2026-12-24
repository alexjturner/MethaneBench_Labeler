# MethaneBench Plume Labeler

A web-based tool for crowd-sourced annotation of methane plumes in multispectral satellite imagery. Part of the [FETCH₄ project](https://fetch4.github.io).  Live version is hosted here: [https://bench4.atmos.uw.edu](https://bench4.atmos.uw.edu).

![Instruments](https://img.shields.io/badge/instruments-Sentinel--2%20%7C%20Landsat%204%2F5%20%7C%20Landsat%208%2F9-blue)
![Stack](https://img.shields.io/badge/stack-FastAPI%20%2B%20SQLite-green)

![Screenshot of the labeling interface](docs/screenshot.png)

## Overview

Users are presented with satellite scenes one at a time and asked to draw polygons around any visible methane plumes, or indicate that no plume is present. Labels are stored in a local SQLite database and can be exported as JSON.

**Spectral views available per scene:**
- **RGB** — true-colour composite (percentile-stretched)
- **methane** — methane signal: the differential ratio dR = (SWIR1 − SWIR2) / (SWIR1 + SWIR2) as a per-pixel z-score against the site's other acquisitions from the same year (all years if fewer than 5), leaving out their cloudy pixels; fixed ±3 colour range
- **Hi-res** — Esri World Imagery basemap of the scene area (live, context only; not from the scene date)
- **SWIR1 / SWIR2** — the two SWIR bands on their own, greyscale (Sentinel-2 B11/B12, Landsat 8/9 B6/B7, Landsat 4/5 B5/B7); methane darkens SWIR2 but not SWIR1
- **Albedo** — broadband shortwave albedo from TOA reflectance (Liang 2001), fixed 0–0.5 range; dark surfaces mean noisier methane values
- **NDVI** — vegetation index for context
- **Mask** — cloud / cloud-shadow mask from the satellite product (Cloud Score+ for Sentinel-2, QA_PIXEL for Landsat); can also be overlaid on any view

**Calibration scenes** (defined in `lists/calibration.txt`) are shown to every user first, in priority order, before random scenes are served. This ensures inter-annotator agreement can be assessed on a common set.

## Requirements

- Python ≥ 3.11
- [pixi](https://pixi.sh) (recommended) **or** pip

Dependencies: `fastapi`, `uvicorn`, `netCDF4`, `numpy`, `Pillow`, `matplotlib`, `pydantic`

## Installation

**With pixi:**
```bash
pixi install
```

**With pip:**
```bash
pip install -r requirements.txt
```

## Running

**Local development** (imagery served from `./imagery`):
```bash
pixi run dev
# or
IMAGERY_PATH=./imagery uvicorn app:app --host 127.0.0.1 --port 8000
```

**Production:**
```bash
IMAGERY_PATH=/path/to/imagery uvicorn app:app --host 0.0.0.0 --port 8000
```

Then open `http://localhost:8000` in a browser.

## Configuration

All configuration is via environment variables:

| Variable | Default | Description |
|---|---|---|
| `IMAGERY_PATH` | `./imagery` | Path to the imagery folder |
| `DB_PATH` | `./labels.db` | Path to the SQLite labels database |
| `CALIBRATION_FILE` | `./lists/calibration.txt` | Path to calibration scene list (`archive/calibration_scenes.txt` is the PI's original list, used by `pixi run dev` / `preview` with the `imagery/` test subset) |
| `MAX_INVALID_FRAC` | `0.5` | Acquisitions with more than this fraction of invalid (NaN / all-zero) pixels are never shown |
| `MAX_CLOUD_FRAC` | `0.5` | Acquisitions with more than this fraction of cloudy pixels (files with a `cloud_mask`) are never shown |
| `SCENES_FILE` | (none) | Scene list served after calibration (same format as the calibration file); without it every loaded scene is served |
| `CALIBRATION_KEY` | `<calibration file stem>_key.json` | Answer key for training / test mode |
| `SITE_CACHE_MB` | `2000` | Memory for pixel arrays. Each site's file is read when one of its scenes is first served and dropped least-recently-used first |
| `INDEX_CACHE` | `./imagery_index_cache.json` | Startup index of every file (dates, shape, invalid / cloud fractions). A restart only rescans new or changed files |
| `VERBOSE_LOAD` | `0` | `1` prints every indexed file at startup (otherwise only files with excluded scenes) |
| `SCENE_METRICS_FILE` | `./lists/scene_metrics.csv` | Per-scene quality metrics (`build_scene_metrics.py` in MethaneBench_EDA), saved with each label |

## Imagery format

Imagery is stored as NetCDF4 files under `IMAGERY_PATH`, organized by instrument:

```
imagery/
  sentinel2/       # Sentinel-2 scenes
  landsat_89/      # Landsat 8/9 scenes
  landsat_45/      # Landsat 4/5 scenes
```

Each `.nc` file contains all acquisitions for one geographic location. Expected variables:

| Variable | Shape | Description |
|---|---|---|
| `channels` | `(n_acq, H, W, 6)` | Blue, Green, Red, NIR, SWIR1, SWIR2 |
| `year` | `(n_acq,)` | Acquisition year |
| `month` | `(n_acq,)` | Acquisition month |
| `day` | `(n_acq,)` | Acquisition day |
| `clat` | scalar | Center latitude |
| `clon` | scalar | Center longitude |
| `resolution` | scalar | Pixel resolution (m) |

## Calibration scenes

`lists/calibration.txt` lists scenes shown to every user before random scenes are served. Format:

```
# instrument  clat     clon    acq_idx  # date (comment)
sentinel2      38.4940  54.1980  0       # 2015-08-29
landsat_89     38.4940  54.1980  5       # 2019-06-12
```

Lines starting with `#` are ignored. If the file is not found, the first 10 shuffled scenes are used as a fallback.

## Reference data and lists

This repo serves scenes and stores labels; it does not build them. The processing for the
reference data lives in the **MethaneBench_EDA** repo (`data_processing/`): Earth Engine pulls,
reference detections from published studies, the calibration, main and HOLD lists in `lists/`,
the training / test answer key (`lists/calibration_key.json`) and the per-scene metrics
(`lists/scene_metrics.csv`). Those scripts write into this checkout; see
`data_processing/README.md` there for how to rebuild them.

## API endpoints

| Method | Path | Description |
|---|---|---|
| `POST` | `/api/user/login` | Register or retrieve a user |
| `GET` | `/api/scene/next?user_id=` | Get the next unlabeled scene |
| `POST` | `/api/label` | Submit a label |
| `GET` | `/api/render?scene_id=&view=&vmin=&vmax=` | Re-render a view with custom colormap range |
| `GET` | `/api/stats` | Total labels, users, and scenes |
| `GET` | `/api/export/labels` | Export all labels and users as JSON |

## Exporting labels

Navigate to `/api/export/labels` (or click the link in the footer) to download a JSON file containing all submitted labels and user metadata.

## Live site (bench4.atmos.uw.edu)

The live site runs on **funnel** from `/home/disk/funnel/bench4`, a clone of this repo, on port
**63951**. Apache serves that folder as plain files (`/` is `static/index.html`) and forwards
`/api/` to `localhost:63951`. funnel does not see `/home/disk/hermes00`, so everything the
server reads or writes is in `private/` inside the live folder, which Apache refuses to serve
(its own `.htaccess`: `Require all denied`):

| `private/...` | What |
|---|---|
| `deploy/` | copy of the deploy imagery (`/home/disk/hermes00/hikarim/MethaneBench/data/deploy`, links followed) |
| `labels_v2.db` | the label database |
| `app.log`, `imagery_index_cache.json` | server log and startup index |

Never put a database, log or other user data anywhere else in the live folder: it would be
downloadable. `/api/export/labels` is public too, so it leaves out users' email addresses.

- `start_app.csh`: starts the server from the folder it is in, using `private/` when it exists
- `check_running.csh`: watchdog, every 5 minutes from the crontab of the account that runs the server:
  `*/5 * * * * /home/disk/funnel/bench4/check_running.csh`
- `restart_app.csh`: stop and start again after an update

Update after new lists (from a machine that sees both disks, e.g. h1):

```tcsh
cd /home/disk/funnel/bench4
git pull
pixi install        # only if pixi.toml / pixi.lock changed
rsync -aL --delete /home/disk/hermes00/hikarim/MethaneBench/data/deploy/ private/deploy/
./restart_app.csh   # on funnel, as the account that runs the server; or wait for check_running
```

Back up `private/labels_v2.db` now and then (e.g. `cp -p private/labels_v2.db private/labels_v2_$(date +%F).db`).

## Deployment behind Apache

The app serves its own frontend at `/` — no separate redirect file is needed. Proxy all requests to uvicorn in your VirtualHost:

```apacheconf
ProxyPass        /  http://127.0.0.1:8000/
ProxyPassReverse /  http://127.0.0.1:8000/
```

If the app is mounted at a subpath (e.g. `/labeler/`), set FastAPI's `root_path`:

```bash
uvicorn app:app --root-path /labeler --host 0.0.0.0 --port 8000
```

## Database

`labels.db` is created automatically on first startup — no setup required. It is excluded from version control (`.gitignore`) since it contains user data. Back it up separately in production.

## Contact

- [Hikari Murayama](https://hikari-murayama.github.io/) - Unviersity of Washington
- [Shanyu Zhou](https://www.linkedin.com/in/shanyu-zhou-066897138/) - MIT
- [Sherrie Wang](https://sherriewang.github.io/) - MIT
- [Daniel Varon](https://www.varon.org/) - MIT
- [Alex Turner](https://alexjturner.github.io/) — University of Washington


## License

See [LICENSE](LICENSE).
