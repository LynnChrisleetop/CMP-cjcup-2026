#!/usr/bin/env bash
set -uo pipefail
cd -- "$(dirname -- "$0")"
profile="$1"
case "$profile" in paper_schedule|history) ;; *) exit 2;; esac
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
printf '%s\t%s\t%s\n' "$(date -Iseconds)" "crossover/$profile" started >> queue.tsv
"$p" -Bu crossover.py "$profile" > "crossover/$profile/worker.log" 2>&1
rc=$?
printf '%s\t%s\t%s\n' "$(date -Iseconds)" "crossover/$profile" "$rc" >> queue.tsv
exit "$rc"
