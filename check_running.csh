#!/bin/tcsh
# Watchdog (cron): start the live labeler if it is not running
set check=`ps uxwww | grep "uvicorn app:app" | grep "63951" | grep -v grep`
if ("$check" == "") then
/home/disk/funnel/bench4/start_app.csh
endif
