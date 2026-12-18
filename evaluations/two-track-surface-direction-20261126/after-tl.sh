#!/bin/bash
set -e
cd "$(dirname "$0")"
pid=$(cat tl.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 4; done
test -s IL7RA/tangent/pxdesign-preflight.json
test -s IL7RA/new-footprint/pxdesign-preflight.json
bash run-stage.sh IL7RA/paired IL7RA/dispatcher.log bash IL7RA/execute-routes.sh
