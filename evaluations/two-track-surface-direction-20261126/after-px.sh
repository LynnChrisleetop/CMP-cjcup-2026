#!/bin/bash
set -e
cd "$(dirname "$0")"
pid=$(cat il.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 4; done
test "$(awk -F '\t' '$2=="IL7RA/paired"{s=$3}END{print s}' queue.tsv)" = 0
bash run-stage.sh IL7RA/pose-followup IL7RA/pose-followup.log bash IL7RA/execute-fixed.sh
