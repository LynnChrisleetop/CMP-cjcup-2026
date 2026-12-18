#!/bin/bash
set -e
cd "$(dirname "$0")"
pid=$(cat fixed.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 4; done
test -s IL7RA/route-a/pxdesign-preflight.json
test -s IL7RA/route-b/pxdesign-preflight.json
bash run-stage.sh IL7RA/paired IL7RA/dispatcher.log bash IL7RA/execute-arms.sh
