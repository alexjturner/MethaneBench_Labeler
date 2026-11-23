# MethaneBench labeler: to-do

## On the server

- [x] Set up `gee-imagery` there and log in to Earth Engine (project `buyouts-432422`)
- [x] ~~Copy the T7 drive pulls~~ re-pulled fresh on the server instead (`/home/disk/hermes00/hikarim/MethaneBench/data/existing_studies`, = `$DATA`)
- [x] ~~Run the test deployment on `imagery_ref`~~: superseded by the deploy folder (`pixi run preview-deploy`), tested
- [x] Fuller MARS-S2L pull (6 + 6 dates per site and sensor; 5,317 target scenes, `$DATA/mars_s2l/imagery_full`), used by the calibration and list builds
- [ ] Pull more reference detections, so the calibration set does not rest on MARS-S2L alone:
  - [x] He et al. 2024, PNAS: 776 Landsat 5 plumes (114 sites) pulled, 160 targets (`he_targets.py`); plus their 939 hand-labelled S2/L8/L7 training scenes (`he_labels_targets.py`, 216 targets; agree with MARS on 403 of 446 shared days)
  - [x] ~~Ehret et al. 2022~~: the SI XLSX has only flux and country (no positions or dates); not usable. Could ask the authors for the full list
  - [x] Irakulis-Loitxate et al. 2022: positions from SI Table S2, dates digitized from Fig. S7 (`irakulis_targets.py`; check in `irakulis_check.txt`). Goturdepe/Barsa-Gelmez unreadable (overlapping orbits). 79 targets, no flux
  - [x] Varon et al. 2021, AMT: no detection table in the paper; the 11 dates stated in the text are in `$DATA/varon2021/targets/varon_targets.txt` (MARS agrees on all 10 it has). The full series is only in Figs. 6 and 8
  - [x] Ehrenberg AZ 2021 controlled releases: in MARS-S2L (7 plume dates, 19 Oct – 3 Nov 2021), pulled with `release_targets.py`
  - [x] Metered release rates (`release_targets.py --sherwin --sherwin2022`): Ehrenberg 2021 (Sherwin et al. 2023, 7 plume dates) and Casa Grande 2022 (Sherwin et al. 2024 AMT, Zenodo 10149991 in `$DATA/sherwin2024`): 7 plume dates now carry the metered rate; 2 in-window MARS no-plume dates had the release off (0 and 4.9 kg/h) and are now no-plume answers; 2 Landsat dates (2022-11-03, 1302 kg/h; 2022-11-11, 1387 kg/h) had gas released but MARS saw no plume, kept flagged and not used as answers
  - [ ] Casa Grande 2024 metered rates: no published data found yet (keeps the MARS flux estimate)
  - [ ] MethaneS2CM (Hugging Face, CC BY-NC): Carbon Mapper plumes paired with Sentinel-2; use as candidate sites, not answers (plumes may not show in Sentinel-2). Metadata only in `$DATA/methanes2cm/meta` (split CSVs have no dates); 5,589 of 5,593 plumes matched to the Carbon Mapper public catalogue (`$DATA/carbonmapper_catalog/plume_catalog_20261120.csv`, 38,606 CH4 plumes, no login) for dates -> `plumes_with_dates.csv`. 935 plumes >= 1 t/h, 771 of them at 500 sites we don't have (406 oil & gas, 246 landfill, 80 coal; 338 EMIT, 433 airborne). Same-day overpasses (`cm_overpasses.py --match`, Earth Engine metadata only): 507 plume-sensor pairs with a same-day image (tile cloud <= 50 %; median 1.3 h from the Carbon Mapper detection) -> 440 targets at 312 sites (`$DATA/methanes2cm/targets`), pulled to `$DATA/methanes2cm/imagery`; in `build_lists.py` as soft references (source `carbonmapper`, never calibration). Lists rebuilt (`--keep-calibration`): main list 3,803 scenes at 711 sites, 351 with a Carbon Mapper reference (they share the 15 % country cap, which reshuffled ~695 capped US / Turkmenistan / Algeria scenes); hold 4,123; deploy 1,145 files; check_sources 54/54. Then --per-site 8 -> 12 (2026-11-20) to reach ~5,000 scenes: main list 5,139 scenes at 711 sites (28 % plume), country cap 690; hold 4123; deploy 1,148 files; calibration and answer key unchanged; check_sources 54/54. Coverage figure: data_processing/eda_coverage.py (reads lists/pool.csv). Countries now from MARS's own attribution at MARS locations (2 km), else Natural Earth 1:50m borders (`data_processing/geo.py`; offshore: nearest coast) instead of 30 km nearest-MARS + bounding boxes ("other" 363 scenes -> 0; also applied to the country cap); sectors of the PI's unlabelled sites from their names (coal / landfill / else oil and gas; unknown 809 -> 5). Main list 5,153 scenes, cap 692; deploy 1,145 files; calibration and key unchanged; check_sources 54/54
  - [ ] Optional: Carbon Mapper Tanager plumes (17,640 CH4, 2024-26, in the same catalogue) through the same overpass check
  - Not using: Rouet-Leduc & Hulbert 2024 (results in doubt), CH4Net (npy with no metadata; matching to site/date looked feasible but skipped), S2MetNet (simulated plumes)

## Calibration set

- [x] Emitter locations from all sources compiled: `data_processing/compile_emitters.py` -> `$DATA/reference_emitters/emitter_locations.csv`, `emitter_sites.csv`
- [x] PI's cited papers pulled to `$DATA/<study>/`: Gorroño 2023, Schuit 2023 (+ TROPOMI 2021 list, high-res scene table), Guanter 2026 (+ MethaneSAT plume tables), Lauvaux 2022 (arXiv)
- [x] Browser downloads: Naus 2023, Gvakharia 2017, Cusworth 2022, Frankenberg 2016, Lauvaux 2022 (Science + SM) are in `$DATA/<study>/`
- [x] Read Naus, Gvakharia, Cusworth, Frankenberg, Lauvaux: Naus SI Table S4 (11 S2 super-emitters + GHGSat flare) and Cusworth's Carbon Mapper plume list (Zenodo 5606120) added to `compile_emitters.py`; Lauvaux (TROPOMI list only via Kayrros), Frankenberg (figures only) and Gvakharia (aircraft, no coordinates) give no usable positions
- [x] PI sites with no dated labels (TBD sites and basin points with no cited emitter): 23 sites, 388 scenes added to the main labelling list (not calibration), `build_lists.py`
- [ ] (Labelled now, see above) PI basin points still without a precise emitter within ~5 km: Hassi R'Mel point is 13 km from Naus R01, Basra, Ahvaz, Gachsaran, Widyan, Carlsbad, Shanxi Datong/Qinshui, Kuzbass, Yamburg, Four Corners, Agadem, Niger Delta, Maracaibo, Maturin, Bakken, Ekibastuz
- [ ] PI list citations: Guanter+ ACP 2026 does discuss Widyan (Iran), Zagros, Maturin, Appalachian and West Siberia, but its supplement plume tables only cover Appalachian, Maturin, Zagros, Permian, South Caspian, Amu-Darya, Haynesville (no positions for Widyan or West Siberia); Agadem, Niger Delta, Maracaibo, Ekibastuz, Rumaila have no citation
- [x] Rebuild calibration in the PI's structure on known emitter locations: `data_processing/build_calibration_v2.py` -> `calibration_scenes_v2.txt` + `hold_scenes_v2.txt` (PI's file untouched)
- [x] Served lists: `lists/calibration.txt` (49, easy to hard, incl. cloudy and ambiguous), `lists/labelling.txt` (3,121 at 425 known emitter sites, country cap 15 %), `lists/hold.txt`; deploy folder `data/deploy` (`data_processing/build_lists.py`)
- [ ] Review the calibration contact sheets (`plots/review_sheet/calibration/`, MARS outlines black, He masks magenta) with the PI
- [x] Our Methane layer vs MARS's own enhancement (MBMP), same scene and outline, 720 Landsat plumes (`data_processing/mars_mbmp_contrast.py` + `compare_layers.py`, plot in `plots/compare_layers/`): contrast in noise units agrees (Spearman 0.59; medians 1.18 ours, 1.33 MARS); 108 strong in both, 168 weak in both, only 23 strong in MARS but weak in ours. Faint plumes are mostly faint in MARS too (an earlier raw-z measure had overstated the gap)
- [ ] Only 279 of those 720 plume scenes are both clear and free of a scene-wide Methane-layer shift: the shift issue affects many plume scenes
- [x] ~~Check the live server's memory before deploying (~18 GB for the deploy folder)~~: lazy loading, now < 1 GB + `SITE_CACHE_MB`
- [x] `static/tutorial/ambiguous_no_plume.png` made (by hand, with the other tutorial images)

- [x] Rebuild the tiers so each samples across sources (`$DATA/imagery_ref`, 60 scenes; added a "rate unknown" plume tier)
- [x] ~~Decide with the PI~~: PI's structure, limited to known emitter locations, with the larger set
- [x] ~~Decide whether the PI's sites with no dated labels stay as practice scenes~~: labelled in the main list, not in calibration
- [ ] Tell the PI: several "negative example" CH4Net sites have MARS-confirmed plumes (T21: 96, T23: 28, T8: 8, T4: 5, T2: 4, T13: 1)
- [x] Identify the 2024 controlled-release site in MARS-S2L: `CNT_REL_P0_2024` (41.2760, -110.9300), split "Not Used", 372 images 2020–2024, 0 plumes; used as no-plume scenes
- [ ] Dated labels for coal and landfill sites (Shanxi, Kuzbass, Casablanca): MARS has none (its 14 coal sites and 4 waste sites have 0 plumes, none in Shanxi, Kuzbass or Casablanca); needs another source

## Plume delineations (outlines / masks)

- [x] MARS-S2L analyst outlines (WKT, `plume` column of validated_images_all.csv): S2 + L8/9; drawn on review sheets
- [x] He et al. 2024 hand masks: 663 positive scenes extracted to `$DATA/he2024/masks/` (`pos_labeller_*__0.npz`, per-pixel lat/lon); drawn on review sheets
- [ ] CH4Net (Vaughan 2024): 925 hand masks in `$DATA/vaughan2024/ch4net`, but no site/date metadata (matching skipped)
- [x] MethaneSET L8/9 finetune downloaded to `$DATA/contreras2026_methaneset/l89-finetune` (1.68 GB): its 1,353 plume polygons are MARS's (1,351 of 1,352 identical to the MARS CSV, IoU > 0.99; 1 at 0.87; 1 not in our CSV), so no new Landsat delineations. It does add MARS's own MBMP enhancement (`ch4` leaf) per plume, a 10 m raster mask, three extra backgrounds and OmniCloudMask cloud fractions
- [x] Carbon Mapper 2020-21 airborne rasters downloaded to `$DATA/cusworth2022/geotiffs` (130 MB); 178 of its plumes fall in our US chips but only 1 on a date we have imagery (229 kg/h), so no same-day outlines for our scenes. The GEE community copy (`projects/sat-io/open-datasets/carbon-mapper/plume_geo`) needs the GEE community catalog "insiders" programme, which our project lacks
- [x] MethaneSET S2 finetune index (`$DATA/contreras2026_methaneset/s2-finetune/.tacocat`): 3,602 of 3,605 samples are MARS-S2L S2 plumes on the same site and date, so no new scenes (as for L8/9)
- [ ] MethaneSET (Contreras et al., Sci. Data, under review; HF tacofoundation/methaneset): S2 finetune 3,552 (6.1 GB) and L8/9 finetune 1,353 (1.7 GB) plume chips with expert-verified masks, CRS/geotransform and dates per sample; masks from IMEO MARS (so largely overlap MARS-S2L); EMIT subset (1.2 TB) has IMEO + Carbon Mapper masks. Licence CC BY-NC-SA 4.0 on HF, CC-BY-4.0 on source.coop for L8/9 (check)
- [ ] MethaneS2CM (HF H1deaki/MethaneS2CM, CC BY-NC 4.0; masks-only: Lucab95/MethaneS2CM_plume_only): Carbon Mapper plume masks reprojected onto 32 x 32 S2 chips; plumes from airborne/EMIT, may not show in S2
- [ ] Carbon Mapper data portal API (registration; includes satellite EMIT / Tanager plumes, more likely to match our dates than the airborne set)
- [ ] Schuit 2023 high-res scenes: 15 GHGSat / PRISMA / S2 plume images embedded in the Zenodo map (could be thresholded into masks)
- [ ] Figures only (would need digitizing): Irakulis Fig. S4 (PRISMA/ZY1), Naus Fig. S5 (S2 per site), Varon Figs. 2/4, Frankenberg (AVIRIS-NG)
- Not useful for S2/Landsat delineations: STARCOP (AVIRIS-NG airborne), Guanter 2026 (source points only), Ehret, Lauvaux, Sherwin, Gvakharia

## Labeler

- [ ] Commit and open a PR for `gee-imagery` (never push to main)
- [ ] Live deploy (PI, as `turneraj` on the web host): pull, `pixi install`, run the new `start_app.csh` (deploy folder, `labels_v2.db`); check the host can read the deploy folder. Live site is down until then (`start_app.csh` used the system uvicorn, which has no FastAPI)
- [x] End-of-test review: correct and missed test scenes with reference outlines
- [x] Data processing scripts moved to `data_processing/` (run from the repo root)
- [ ] (Tabled with the PI, not essential now) Scene-wide shifts in the Methane layer (~25% of scenes off by > 1σ); median centring on hold
- [x] Tutorial images on the instructions page (good, too large, not a plume, ambiguous: no plume) in `static/tutorial/`
- [x] Gap beside the thumbnails: the toolbar above the image no longer sets the panel width (it wraps instead)
- [x] Memory use with many large files: lazy loading (per-site LRU cache `SITE_CACHE_MB`, startup index cached in `INDEX_CACHE`); scene ids, lists and rendered images identical to the eager loader; peak memory 17.8 GB -> 0.75 GB
- [x] Training / test mode: first 15 calibration scenes give feedback (answer, reference outline, overlap, explanation), the other 34 are a scored test with a summary at the end (`build_calibration_key.py`, `app.py`, `static/index.html`); tested through the API and in headless Chromium
- [x] ~~Consider moving one cloudy and one ambiguous example into training~~: kept as is (the test has 6 cloudy and 2 ambiguous scenes)
- [ ] Decide with the PI: whether the test score gates the main list or only weights labels (now recorded only)
- [ ] MARS outlines are often tighter than the visible plume, so outline overlap is a rough guide, not a grade

## Data and admin

- [ ] Licences with the PI: MARS-S2L CC BY-NC-SA 4.0, Stanford releases CC BY 4.0, MethaneS2CM CC BY-NC 4.0
- [ ] Laptop storage: swap in the compact `imagery_gee*` folders, delete raw copies, the truncated `imagery_20260613.tar.gz` and the empty `imagery_gee_extra_landsat/` (needs OK)
- [ ] Commit the EDA scripts on `gee-eda` in MethaneBench_EDA (staged, not committed)
- [ ] Methods doc: add the new reference sources once pulled; verify the references marked "to verify"
