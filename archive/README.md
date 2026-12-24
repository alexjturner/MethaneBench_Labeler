# Archive: earlier scene lists

Earlier versions of the scene lists, kept for reference. None of them is served; the live
lists are in `../lists/` (built by `build_lists.py` in MethaneBench_EDA).

| File | What |
|---|---|
| `calibration_scenes.txt` | The PI's original calibration list (148 scenes, tiers 1 / 2 / 6 and TBD sites). Still read by the MethaneBench_EDA scripts as the list of PI sites (`paths.PI_LIST`), and served by `pixi run dev` / `preview` with the original `imagery/` test subset. |
| `calibration_scenes_v2.txt` | Calibration v2: the PI's set-up on the reference datasets (`build_calibration_v2.py`), replaced by `lists/calibration.txt`. |
| `hold_scenes_v2.txt` | HOLD v2: unlabelled scenes at known emitter sites from the same build, replaced by `lists/hold.txt`. |

Not in git (`*.db` is ignored; it holds users' emails): `labels_bench4_2026-10-07.db` is a
read-only copy of the old live site's `/home/disk/funnel/bench4/labels.db` (83 labels from 29
users, the last on 2026-10-07; old imagery, so its scene ids do not match the new site's).
