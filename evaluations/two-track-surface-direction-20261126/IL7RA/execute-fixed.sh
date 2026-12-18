#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
for n in tangent new-footprint; do
 d="IL7RA/fixed-$n"
 [[ -s "$d/INPUT-SHA256SUMS" && -s "IL7RA/$n/stage-counts.json" ]] || continue
 (cd "$d"; sha256sum --check --quiet INPUT-SHA256SUMS)
 "$p" - "$n" <<'PY'
import sys,json
from pathlib import Path
p=Path('IL7RA')/sys.argv[1]
assert json.loads((p/'generation-state.json').read_text())['stage']=='complete'
PY
 if "$p" - "$n" <<'PY'
import json,sys
from pathlib import Path
p=Path('IL7RA')/sys.argv[1];s=json.loads((p/'stage-counts.json').read_text())
d=p.with_name('fixed-'+p.name)
sys.exit(0 if s['geometry_pass_backbone_families']==0 and json.loads((d/'panel.json').read_text()) else 1)
PY
 then
 cp "$d/cpu-proposals.json" "$d/ledger-proposals.json"
 "$p" - "$d" <<'PYMETA'
import json,sys
from pathlib import Path
d=Path(sys.argv[1]);proposals=json.loads((d/'ledger-proposals.json').read_text());panel=json.loads((d/'panel.json').read_text())
counts=dict(stage='fixed_pose_experimental_arm',raw_backbones=0,reused_cpu_pose_backbones=1,
  geometry_pass_backbone_families=1,generated_sequences=len(proposals),
  passed_sequence_dedup=sum(r['geometry_pass'] for r in proposals),representatives_sent_for_monomer=len(panel))
(d/'stage-counts.json').write_text(json.dumps(counts,indent=2)+'\n')
PYMETA
 "$p" -Bu evaluate.py "$PWD/$d" IL7RA independent
 "$p" -Bu "$d/finish.py"
 (cd "$d"; sha256sum alternate-results.json stage-counts.json ledger-proposals.json decisions.json panel.json > RESULTS-SHA256SUMS)
 fi
done
