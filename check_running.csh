#!/bin/tcsh
# Watchdog (cron, every 5 minutes): start the live labeler if it is not running.
# Only looks at your own processes, so run it from the crontab of whoever runs the server.
set check=`ps uxwww | grep "uvicorn app:app" | grep "63951" | grep -v grep`
if ("$check" == "") then
`dirname $0`/start_app.csh
endif
