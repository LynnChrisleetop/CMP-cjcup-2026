#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python
export CUDA_VISIBLE_DEVICES=0
"$p" -u pair.py "$@"
exitcode=$?
analysis_python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
"$analysis_python" -u finalize.py > finalize.log 2>&1
analysis_exitcode=$?
printf '%s\n' "$analysis_exitcode" > finalize.exit
if [[ "$exitcode" == 0 && "$analysis_exitcode" != 0 ]]; then
  exitcode=$analysis_exitcode
fi
printf '%s\n' "$exitcode" > pair.exit
if [[ -d af2-pair ]]; then
  find af2-pair -type f -print0 | sort -z | xargs -0 -r sha256sum > AF2-ARTIFACT-SHA256SUMS
  for outcome in pose-audit.json pair-outcomes.json pair-assessment.json central-evaluation-proposals.json pair.exit finalize.exit; do
    if [[ -f "$outcome" ]]; then sha256sum "$outcome" >> AF2-ARTIFACT-SHA256SUMS; fi
  done
fi
exit "$exitcode"
