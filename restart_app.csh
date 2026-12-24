#!/bin/tcsh
# Restart the live labeler after an update (git pull / pixi install in this folder)
pkill -u `whoami` -f "uvicorn app:app.*63951"
sleep 2
`dirname $0`/start_app.csh
set d = `dirname $0`
if (-d $d/private) set d = $d/private
echo "Restarted; startup takes ~10 s. Check with: tail -f $d/app.log"
