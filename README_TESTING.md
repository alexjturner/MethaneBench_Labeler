# Testing changes without touching the live site

The live labeler ([bench4.atmos.uw.edu](https://bench4.atmos.uw.edu)) runs from
`/home/disk/funnel/bench4` via `start_app.csh` on port **63951**, with its
database at `/home/disk/funnel/bench4/labels.db`. To try out a branch (e.g. GUI
changes), run a second copy from your own checkout on a different port, with
its own database and a small local subset of the imagery.

Nothing below reads from or writes to the live `labels.db`, and the live
server keeps running untouched.

## 1. Get a test imagery subset (one-time)

The full imagery set (~15 GB) lives in `/home/disk/funnel/bench4/imagery`.
Copy a ~2 GB subset of 20 files into `./imagery` (`*.nc` files there are
git-ignored). Each file holds all acquisitions for one site and one sensor.

The subset is drawn from sites in `calibration_scenes.txt` to cover all three
sensors and a range of regions and scene types:

| Site | Sentinel-2 | Landsat 8/9 | Landsat 4/5 |
|---|:-:|:-:|:-:|
| Korpeje compressor, Turkmenistan (CH4Net T17) | ✓ | ✓ | ✓ |
| Hassi R'Mel gas field, Algeria | ✓ | ✓ | ✓ |
| Permian Basin Midland compressor, TX | ✓ | ✓ | ✓ |
| Basra oil fields, Iraq | ✓ | | ✓ |
| Shanxi coal, Datong basin, China | ✓ | ✓ | |
| Kuzbass coal basin, Russia | ✓ | ✓ | |
| Yamburg gas field, W. Siberia (Arctic) | ✓ | | |
| Casablanca-Mediouna landfill, Morocco | | ✓ | |
| Niger Delta, Nigeria | ✓ | | |
| Lake Maracaibo, Venezuela | ✓ | | |
| CH4Net T23, Turkmenistan (negative example) | ✓ | | |

```tcsh
cd /path/to/MethaneBench_Labeler
set SRC = /home/disk/funnel/bench4/imagery
foreach f ( \
    sentinel2/sentinel2_channel_38.494_54.198.nc \
    landsat_89/landsat8_9_channel_38.494_54.198.nc \
    landsat_45/landsat4_5_channel_38.494_54.198.nc \
    sentinel2/sentinel2_channel_32.947_3.171.nc \
    landsat_89/landsat8_9_channel_32.947_3.171.nc \
    landsat_45/landsat4_5_channel_32.947_3.171.nc \
    sentinel2/sentinel2_channel_31.731_-102.042.nc \
    landsat_89/landsat8_9_channel_31.731_-102.042.nc \
    landsat_45/landsat4_5_channel_31.731_-102.042.nc \
    sentinel2/sentinel2_channel_30.509_47.816.nc \
    landsat_45/landsat4_5_channel_30.509_47.816.nc \
    sentinel2/sentinel2_channel_40.094_113.291.nc \
    landsat_89/landsat8_9_channel_40.094_113.291.nc \
    sentinel2/sentinel2_channel_54.011_86.096.nc \
    landsat_89/landsat8_9_channel_54.011_86.096.nc \
    sentinel2/sentinel2_channel_68.0_75.825.nc \
    landsat_89/landsat8_9_channel_33.483_-7.538.nc \
    sentinel2/sentinel2_channel_4.9_6.5.nc \
    sentinel2/sentinel2_channel_10.2_-71.6.nc \
    sentinel2/sentinel2_channel_37.717_53.927.nc )
  cp -p $SRC/$f imagery/$f
end
```

(Alternatively, set `IMAGERY_PATH=/home/disk/funnel/bench4/imagery` to test
against the full set. That's safe because the app only *reads* imagery, but
startup is slower.)

## 2. Run the test server

```tcsh
git checkout <your-branch>
pixi run preview
```

which is equivalent to:

```tcsh
setenv IMAGERY_PATH ./imagery
setenv DB_PATH ./test_labels.db
setenv MPLCONFIGDIR /tmp
pixi run uvicorn app:app --host 127.0.0.1 --port 8001
```

Wait for `Ready.` in the output, then open <http://localhost:8001>.

- If you're on the server (e.g. a remote desktop session), open it in a browser there.
- If you're on your laptop, forward the port first:
  `ssh -L 8001:localhost:8001 <user>@<server>`, then browse to
  <http://localhost:8001> locally. If the server runs on a compute node behind
  a login host, jump through the login host with `-J`. For example, with the
  test server on `h1` behind `hermes`:

  ```
  ssh -J hikarim@hermes.atmos.uw.edu -L 8001:localhost:8001 hikarim@h1
  ```

Changes to `static/` (HTML/JS/CSS) only need a browser refresh. Changes to
`app.py` need a server restart (Ctrl-C, then `pixi run preview` again), or add
`--reload` to the uvicorn command.

## Things to keep in mind

- **Never use port 63951.** That's the live server.
- **Keep `--host 127.0.0.1`.** `0.0.0.0` would expose the test server publicly.
- **Test labels go to `test_labels.db`** (git-ignored). Delete it to start fresh.
- **Calibration warnings are expected.** With only the subset loaded, startup
  prints `Calibration scene NOT FOUND` for some entries, and others are
  "snapped" to the nearest loaded site with the same acquisition index. This
  only affects the test copy.
- `check_running.csh` (the live watchdog) only looks at the live user's own
  processes, so your test server won't interfere with it. 
# GEE imagery and reference scenes on the server

The `gee-imagery` branch adds imagery pulled from Google Earth Engine
(`gee_fetch.py`), reference scenes with known answers (MARS-S2L and the
Stanford controlled releases) and calibration lists built from them. Below,
`$DATA` is a data folder on the server outside the live `bench4` folder.

## 1. Code and Earth Engine login (one-time)

```tcsh
cd /path/to/MethaneBench_Labeler
git fetch && git checkout gee-imagery
pixi install
pixi run earthengine authenticate --auth_mode=notebook   # headless: paste the code from the browser
```

The pulls use the GEE project `buyouts-432422` (`--project` to change).

On the server, `$DATA` is `/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies`
(one folder per study: papers, supplements, reference data and their GEE pulls; `../aux`
holds other inputs such as OGIM). The scripts are in `data_processing/`; run them from the
repo root. There is
no `tmux` or `screen` there, so run long pulls detached and follow the log:

```tcsh
setsid nohup pixi run python -u data_processing/gee_fetch.py ... >& $DATA/<pull>.log < /dev/null &
```

Re-running a pull resumes it, skipping sites already complete. Files are written
compact (int16); the MARS pull averages about 12 MB per site, sensor and year.

## 2. Reference pulls

Each list below is in the calibration format with the reference label in the
comment; `gee_fetch.py` turns it into a pull folder.

| Source | Targets from | Pull folder |
|---|---|---|
| MARS-S2L (UNEP IMEO analyst labels) | `mars_targets.py` on `mars_s2l/meta/validated_images_all.csv` | `mars_s2l/imagery_full` |
| Stanford controlled releases (Ehrenberg 2021, Casa Grande 2022/2024, 2024 site), MARS-labelled | `release_targets.py` on the same CSV | `controlled_releases/imagery` |
| Varon et al. 2021 (dates stated in the paper) | hand-written `varon2021/targets/varon_targets.txt` | `varon2021/imagery` |
| He et al. 2024 Landsat 5 detections (plumes only, with flux) | `he_targets.py` on `he2024/meta/L5_detections.csv` | `he2024/imagery` |
| He et al. 2024 hand-labelled training scenes (S2/L8, plume + no plume, no flux) | `he_labels_targets.py` on the file list of `augmented_labelled_data.tar.gz` | `he2024/labels_imagery` |
| Irakulis-Loitxate et al. 2022 (Table S2 positions, dates digitized from Fig. S7, no flux) | `irakulis_targets.py` on the SI PDF | `irakulis-loitxate2022/imagery` |
| Carbon Mapper plumes >= 1 t/h from MethaneS2CM (Liu et al. 2025; dates from the Carbon Mapper public catalogue) with a same-day Sentinel-2 / Landsat 8-9 image; soft references, main list only | `cm_overpasses.py` (Earth Engine metadata only) | `methanes2cm/imagery` |

Not used: Ehret et al. 2022 (the SI XLSX has only flux and country, no
positions or dates). The Dryad and ACS files need a browser download.

```tcsh
set CSV = $DATA/mars_s2l/meta/validated_images_all.csv   # from huggingface.co/datasets/UNEP-IMEO/MARS-S2L

pixi run python data_processing/mars_targets.py $CSV --k-plume 6 --k-clear 6 --out $DATA/mars_s2l/targets_full
pixi run python data_processing/gee_fetch.py --calibration $DATA/mars_s2l/targets_full/mars_targets.txt \
    --all --out $DATA/mars_s2l/imagery_full

# metered release rates: Ehrenberg 2021 (Sherwin et al. 2023) and Casa Grande 2022 (Sherwin et al. 2024,
# zenodo.org/doi/10.5281/zenodo.10149991, CC BY 4.0, in $DATA/sherwin2024)
pixi run python data_processing/release_targets.py $CSV --out $DATA/controlled_releases/targets \
    --sherwin $DATA/sherwin2023/Controlled_Release_2021/matchedDF_Satellites_230118c.csv \
    --sherwin2022 $DATA/sherwin2024/Satellite_overpasses_with_release_rates_20230404.csv
pixi run python data_processing/gee_fetch.py --calibration $DATA/controlled_releases/targets/release_targets.txt \
    --all --out $DATA/controlled_releases/imagery

pixi run python data_processing/gee_fetch.py --calibration $DATA/varon2021/targets/varon_targets.txt \
    --all --out $DATA/varon2021/imagery

pixi run python data_processing/he_targets.py $DATA/he2024/meta/L5_detections.csv --out $DATA/he2024/targets
pixi run python data_processing/gee_fetch.py --calibration $DATA/he2024/targets/he_targets.txt --all --out $DATA/he2024/imagery

tar -tzf $DATA/he2024/meta/augmented_labelled_data.tar.gz > $DATA/he2024/meta/augmented_labelled_data_filelist.txt
pixi run python data_processing/he_labels_targets.py $DATA/he2024/meta/augmented_labelled_data_filelist.txt \
    --out $DATA/he2024/labels_targets --mars $CSV
pixi run python data_processing/gee_fetch.py --calibration $DATA/he2024/labels_targets/he_labels_targets.txt \
    --all --out $DATA/he2024/labels_imagery

pixi run python data_processing/irakulis_targets.py $DATA/irakulis-loitxate2022/meta/es1c04873_si_001.pdf \
    --out $DATA/irakulis-loitxate2022/targets --mars $CSV      # also writes irakulis_check.txt
pixi run python data_processing/gee_fetch.py --calibration $DATA/irakulis-loitxate2022/targets/irakulis_targets.txt \
    --all --out $DATA/irakulis-loitxate2022/imagery

# MethaneS2CM metadata (HF H1deaki/MethaneS2CM split CSVs, no images) in $DATA/methanes2cm/meta, matched to the
# Carbon Mapper public catalogue (api.carbonmapper.org/api/v1/catalog/plume-csv, in $DATA/carbonmapper_catalog)
# for dates -> plumes_with_dates.csv; then same-day overpasses and targets:
pixi run python data_processing/cm_overpasses.py           # writes $DATA/methanes2cm/targets/
pixi run python data_processing/gee_fetch.py --calibration $DATA/methanes2cm/targets/methanes2cm_targets.txt \
    --all --out $DATA/methanes2cm/imagery
```

All emitter locations from these sources and the papers cited in the PI's list are
compiled into `$DATA/reference_emitters/emitter_locations.csv` and `emitter_sites.csv`:

```tcsh
pixi run python data_processing/compile_emitters.py --out $DATA/reference_emitters
```

Check free space (`df -h $DATA`) first: the MARS 6 + 6 pull is about 750
site-sensor-years (~9 GB).

## 3. Calibration list and test deployment

`select_calibration.py` draws the obvious / harder / rate unknown / no plume tiers across all
the pulls given (each tier split evenly over sources), links the chosen files
into one imagery folder and writes the list there. acq_idx changes with each
pull, so rerun it after any re-pull.

```tcsh
pixi run python data_processing/select_calibration.py $DATA/mars_s2l/imagery_full \
    $DATA/controlled_releases/imagery $DATA/varon2021/imagery $DATA/he2024/imagery \
    $DATA/he2024/labels_imagery $DATA/irakulis-loitxate2022/imagery --link-dir $DATA/imagery_ref

cd /path/to/MethaneBench_Labeler
setenv IMAGERY_PATH $DATA/imagery_ref
setenv CALIBRATION_FILE $DATA/imagery_ref/calibration_ref.txt
setenv DB_PATH ./test_labels.db
setenv MPLCONFIGDIR /tmp
pixi run uvicorn app:app --host 127.0.0.1 --port 8001
```

`$DATA/imagery_ref/calibration_ref.csv` lists each scene's tier, source, label
and flux. Forward port 8001 as in "Run the test server" above. The same rules
apply: never port 63951, keep `--host 127.0.0.1`.

## 4. Calibration list v2 (PI set-up on the reference data)

`calibration_scenes_v2.txt` keeps the PI's sites, order and sensor/time spread
(`calibration_scenes.txt` is left as is) and swaps each scene for the nearest
reference-labelled date in the chip; scenes with no reference label keep his date
and have no expected answer. It adds further known emitter sites in his tiers 1, 2
and 6. Unlabelled scenes at known-emission sites go to `hold_scenes_v2.txt`
(not served).

```tcsh
pixi run python data_processing/build_calibration_v2.py targets --out $DATA/calibration_v2
pixi run python data_processing/gee_fetch.py --calibration $DATA/calibration_v2/targets.txt \
    --all --out $DATA/calibration_v2/imagery
pixi run python data_processing/build_calibration_v2.py finalize --out $DATA/calibration_v2

setenv IMAGERY_PATH $DATA/calibration_v2/imagery/normalized
setenv CALIBRATION_FILE calibration_scenes_v2.txt
```

## 5. Lists to serve (calibration, main list, HOLD)

`build_lists.py` builds the served lists from all the pulls above (no new pull) and
a folder of symlinks to just the files they use:

| File | What |
|---|---|
| `lists/calibration.txt` | 49 scenes shown first, easy to hard (obvious plumes and clean no-plume scenes, then moderate, then subtle / Landsat 4/5 / partly cloudy, with two "ambiguous" no-plume scenes where the Methane layer lights up); one per site |
| `lists/labelling.txt` | main list: labelled scenes at known emitter sites, shuffled, no country above 15 %; plus scenes at the PI's sites with no dated reference label (TBD sites, basin points with no cited emitter; up to 12 per site and sensor, outside the cap; never in calibration) |
| `lists/hold.txt` | unlabelled clear scenes at known emitter sites; not served |
| `lists/*.csv` | per-scene features (cloud, Methane-layer offset, signal, plume contrast inside the MARS outline) |

Calibration difficulty uses the plume contrast inside MARS's own outline in our Methane layer,
in units of background noise (obvious >= 3, moderate >= 2, subtle >= 1; plumes must reach the
chip centre). `compare_layers.py` shows this contrast agrees with MARS's own enhancement
(MethaneSET `ch4`, step 1 `mars_mbmp_contrast.py`). `review_sheet.py` draws MARS outlines (black)
and He et al. masks (magenta) on the Methane view.

```tcsh
pixi run python data_processing/build_lists.py --deploy /home/disk/hermes00/hikarim/MethaneBench/data/deploy \
    --keep-calibration lists/calibration.csv      # keeps the calibration list fixed; drop it to re-select
pixi run python data_processing/check_sources.py           # re-checks every answer against the raw labels
pixi run python data_processing/eda_coverage.py            # figure: served vs available scenes (lists/pool.csv)
# build_lists.py needs the Natural Earth country borders once: see data_processing/geo.py for the download
pixi run python data_processing/review_sheet.py lists/calibration.csv   # contact sheets, plots/review_sheet/

pixi run preview-deploy      # deploy folder + lists/calibration.txt + lists/labelling.txt, port 8001
```

`preview-deploy` (in `pixi.toml`) sets `IMAGERY_PATH` to the deploy folder, the two lists,
`DB_PATH=./test_labels.db` and port 8001; forward the port as in "Run the test server".

The deploy folder holds about 760 files. Pixel arrays are loaded per site on demand
(`SITE_CACHE_MB`, default 2000), so the app uses well under 1 GB plus that cache (it used about
18 GB when it loaded everything at startup). The first startup scans every file (~80 s) and writes
`imagery_index_cache.json`; later startups take ~6 s and only rescan new or changed files.

## 6. Training / test mode

With an answer key next to the calibration list (`lists/calibration_key.json`, found
automatically for `lists/calibration.txt`, or set `CALIBRATION_KEY`), the first 15
calibration scenes are training and the other 34 a test:

- Training: after each submit the labeller sees whether the scene has a plume, the
  reference outline (MARS / He et al., dashed yellow, on the Methane view), the outline
  overlap and a short explanation, then presses **Next scene**.
- Test: no answers shown; at the end a results popup in three steps: the summary (plume /
  no-plume calls, plumes found, outline overlap), then the test scenes called correctly, then
  the ones missed. Each scene is shown on the Methane view with the reference outline (dashed
  yellow), the labeller's outline (white), both answers, the overlap and the explanation; Back
  steps through them again. Then the main list. (`/api/calibration/review?user_id=...` gives the
  per-scene answers; images come from `/api/scene/<scene_id>/view/zscore.png`.)
- Every calibration answer is scored into the `calibration_scores` table (also in
  `/api/export/labels`); `/api/calibration/summary?user_id=...` gives one labeller's results.
- Without a key file the app behaves as before (no feedback, no scoring).

```tcsh
pixi run python data_processing/build_calibration_key.py --n-train 15   # after build_lists.py
```

The overlap is against MARS's outline, which is often tighter than the visible plume,
so a low overlap is not necessarily a bad outline.

