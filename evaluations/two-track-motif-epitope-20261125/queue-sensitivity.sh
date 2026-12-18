set -uo pipefail
cd -- "$(dirname -- "$0")"
p="$(cat queue-motif.pid)"
while ps -p "$p" -o stat= | grep -Eq '^[^Z]'; do sleep 5; done
py=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
printf '%s\t%s\t%s\n' "$(date -Iseconds)" TL1A-profile-sensitivity started >> queue.tsv
"$py" -Bu sensitivity.py > sensitivity/worker.log 2>&1
rc=$?
printf '%s\t%s\t%s\n' "$(date -Iseconds)" TL1A-profile-sensitivity "$rc" >> queue.tsv
touch SENSITIVITY_QUEUE_EXITED
exit "$rc"
