set -uo pipefail
cd -- "$(dirname -- "$0")"
p="$(cat queue.pid)"
while ps -p "$p" -o stat= | grep -Eq '^[^Z]'; do sleep 5; done
py=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
record() { printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$1" "$2" >> queue.tsv; }
record TL1A-motif started
(
 set -e
 bash TL1A/B/generate.sh
 bash TL1A/B/screen-and-inverse.sh
 cp TL1A/B/selected.json TL1A/B/panel.json
 "$py" -Bu evaluate.py "$PWD/TL1A/B" TL1A independent
) > TL1A/B/queue.log 2>&1
record TL1A-motif "$?"
record Boltz2-diagnostic started
bash orthogonal/run.sh > orthogonal/worker.log 2>&1
record Boltz2-diagnostic "$?"
touch FINAL_QUEUE_EXITED
