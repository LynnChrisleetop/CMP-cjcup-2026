#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
echo "$(date -Iseconds) waiting for TL1A terminal state and idle A100"
idle=0
for i in $(seq 1 480); do
  stage=$(python3 -c 'import json;print(json.load(open("../TL1A/state.json"))["stage"])' 2>/dev/null || :)
  active=$(nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader)
  util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | xargs)
  if [[ "$stage" == complete || "$stage" == failed ]] && [[ "$util" == 0 ]] && [[ -z "$active" || "$active" == '692753, 506 MiB' ]]; then
    idle=$((idle + 1))
    echo "$(date -Iseconds) terminal=$stage idle observation $idle: compute contexts ${active:-none}; GPU util $util%"
    if [[ $idle == 3 ]]; then
      echo "$(date -Iseconds) starting IL7RA paired panel"
      printf '%s\n' "$(date -Iseconds)" > pair.started
      exec bash run-pair.sh
    fi
  else
    idle=0
  fi
  sleep 5
done
echo "$(date -Iseconds) exceeded wait; no GPU job started"
echo 124 > pair.exit
exit 124
