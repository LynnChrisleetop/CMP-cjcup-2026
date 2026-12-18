#!/bin/bash
set -euo pipefail
shopt -s nullglob
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
for f in TL1A/*/decisions.json IL7RA/*/decisions.json; do
 d=$(dirname "$f")
 test -s "$d/properties/summary.json" || "$p" -Bu postcheck.py "$PWD/$d" "${d%%/*}" > "$d/property-worker.log" 2>&1
 "$p" - "$d" <<'PY'
import csv,json,sys
from pathlib import Path
d=Path(sys.argv[1]); rows=json.loads((d/'properties/summary.json').read_text())
ids=[x['id'] for x in rows if x['eligible_to_screen_novelty']]
if ids:
 seq=json.loads((d/'inference/inputs/sequences.json').read_text())
 with (d/'novelty-input.csv').open('w',newline='') as f:
  o=csv.writer(f);o.writerow(['name','sequence']);o.writerows((x,seq[x]) for x in ids)
PY
 if test -s "$d/novelty-input.csv"; then
   "$p" -Bu evidence/novelty_round.py --track "${d%%/*}" --candidate-input "$PWD/$d/novelty-input.csv" --output "$PWD/$d/round-novelty.json"
 fi
done
"$p" -Bu advance-drafts.py
"$p" -Bu finalize-ledger.py
test -f ledger-apply.json || "$p" -Bu finalize-ledger.py --apply
"$p" -Bu finalize-ledger.py
