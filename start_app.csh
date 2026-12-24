#!/bin/tcsh
# Start the live labeler (bench4.atmos.uw.edu) on port 63951 from the folder this script is in
# (the live copy, e.g. /home/disk/hermes00/hikarim/MethaneBench/live). check_running.csh calls
# this when the server is not running. Needs the pixi environment: run `pixi install` in this
# folder once after each pull that changes pixi.toml / pixi.lock.
cd `dirname $0`
set here = `pwd`
/bin/rm -f app.log
setenv MPLCONFIGDIR /tmp
# Reference-data deployment: calibration (training / test) then the main labelling list
setenv IMAGERY_PATH     /home/disk/hermes00/hikarim/MethaneBench/data/deploy
setenv CALIBRATION_FILE lists/calibration.txt
setenv SCENES_FILE      lists/labelling.txt
# Scene ids depend on the imagery folder, so the old labels.db (old imagery) is not reused
setenv DB_PATH          $here/labels_v2.db
# uvicorn from the pixi environment directly, so cron needs no pixi on its PATH
$here/.pixi/envs/default/bin/uvicorn app:app --host=localhost --port=63951 >& app.log &
