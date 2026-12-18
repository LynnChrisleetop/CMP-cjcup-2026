set -uo pipefail
cd -- "$(dirname -- "$0")"
p="$(cat history/TL1A/worker.pid)"
while ps -p "$p" -o stat= | grep -Eq '^[^Z]'; do sleep 5; done
py=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
record() { printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$1" "$2" >> queue.tsv; }
record TL1A-history-screen finished
record IL7RA-epitope started
(
 set -e
 bash IL7RA/run-generation.sh
 cp IL7RA/selected.json IL7RA/panel.json
 "$py" -Bu evaluate.py "$PWD/IL7RA" IL7RA independent
) > IL7RA/queue.log 2>&1
record IL7RA-epitope "$?"
record TL1A-local started
"$py" -Bu evaluate.py "$PWD/TL1A/A" TL1A interface > TL1A/A/evaluate.log 2>&1
record TL1A-local "$?"
record TL1A-history started
"$py" -Bu evaluate.py "$PWD/history/TL1A" TL1A history > history/TL1A/evaluate.log 2>&1
record TL1A-history "$?"
touch QUEUE_EXITED
