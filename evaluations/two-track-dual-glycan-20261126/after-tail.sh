#!/bin/bash
set -e
cd "$(dirname "$0")"
pid=$(cat tail.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 4; done
bash run-stage.sh IL7RA/boltz-contrast IL7RA/boltz-contrast/dispatcher.log bash IL7RA/execute-contrast.sh
