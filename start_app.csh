#!/bin/tcsh
# Start the live labeler (bench4.atmos.uw.edu) on port 63951 from the folder this script is in
# (the live copy, /home/disk/funnel/bench4). check_running.csh calls this when the server is not
# running. Needs the pixi environment: run `pixi install` in this folder once after each pull that
# changes pixi.toml / pixi.lock.
#
# Apache serves the live folder itself as plain files (only /api goes to this server), so the
# database, log, index cache and imagery live in private/, which has its own .htaccess
# ("Require all denied"). Without a private/ folder (a test copy elsewhere) they stay in this
# folder and the imagery comes from the deploy folder on hermes00.
cd `dirname $0`
set here = `pwd`
if (-d $here/private) then
    set data = $here/private
    setenv IMAGERY_PATH $data/deploy
else
    set data = $here
    setenv IMAGERY_PATH /home/disk/hermes00/hikarim/MethaneBench/data/deploy
endif
set log = $data/app.log
/bin/rm -f $log
setenv MPLCONFIGDIR /tmp
# Reference-data deployment: calibration (training / test) then the main labelling list
setenv CALIBRATION_FILE lists/calibration.txt
setenv SCENES_FILE      lists/labelling.txt
# Scene ids depend on the imagery folder, so the old labels.db (old imagery) is not reused
setenv DB_PATH          $data/labels_v2.db
setenv INDEX_CACHE      $data/imagery_index_cache.json
# uvicorn from the pixi environment directly, so cron needs no pixi on its PATH
$here/.pixi/envs/default/bin/uvicorn app:app --host=localhost --port=63951 >& $log &
