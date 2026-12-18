#!/usr/bin/env bash
# Extract designs from one or more generation run dirs, run the VHH compliance
# check, then score them with the official-metric ESMFold2 harness.
# usage: pipeline_round.sh <eval_name> <target_copies> <run_dir> [run_dir...]
set -u
CUP=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
PY=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
W="$CUP/runs/TL1A/esmfold2-calibration-20261120/weights-xet"
export PYTHONPATH="$CUP/runs/TL1A/esmfold2-calibration-20261120/biohub-esm"
cd "$CUP"

EVAL=$1; COPIES=$2; shift 2
WORK="runs/TNFA/rounds/$EVAL"
mkdir -p "$WORK"

echo "=== [$(date -Is)] extract from: $* ==="
i=0
for r in "$@"; do
  i=$((i+1))
  "$PY" tools/tnfa/extract_boltzgen_designs.py "$r" \
    --out "$WORK/part$i.json" --manifest "$WORK/part$i.manifest.json" 2>&1 | tail -2
done

"$PY" - "$WORK" <<'PY'
import json, sys
from pathlib import Path
work = Path(sys.argv[1])
merged = {}
for p in sorted(work.glob('part*.json')):
    merged.update(json.loads(p.read_text()))
(work/'binders.json').write_text(json.dumps(merged, indent=2)+'\n')
with (work/'binders.fasta').open('w') as fh:
    for k, v in merged.items():
        fh.write(f'>{k}\n{v}\n')
print(f'merged {len(merged)} designs -> {work}/binders.json')
PY

echo
echo "=== compliance ==="
"$PY" tools/tnfa/check_vhh_compliance.py "$WORK/binders.fasta" \
  --template vendor/tnfa-vhh/scaffold/vhh_template.json \
  --out "$WORK/compliance.json" || true

echo
echo "=== scoring (target_copies=$COPIES) ==="
OUT="evaluations/TNFA/$EVAL"
mkdir -p "$OUT"
for gpu in 0 1; do
  CUDA_VISIBLE_DEVICES=$gpu "$PY" -u tools/tnfa/score_esmfold2.py \
    --weights "$W" \
    --target-fasta targets/TNFA/official_human.fasta \
    --target-msa runs/TNFA/msa-20261128/target_clean.a3m \
    --target-copies "$COPIES" \
    --binders "$WORK/binders.json" \
    --out-dir "$OUT" \
    --ipsae-script vendor/tnfa-vhh/ipsae/ipsae-pinned.py \
    --seed 42 --loops 20 --steps 200 \
    --shard $gpu --num-shards 2 > "/tmp/score-$EVAL-$gpu.log" 2>&1 &
done
wait
echo "=== [$(date -Is)] done ==="
"$PY" - "$OUT" <<'PY'
import json, glob, sys
from pathlib import Path
root = Path(sys.argv[1])
rows = [json.loads(Path(f).read_text()) for f in glob.glob(str(root/'*/result.json'))]
rows.sort(key=lambda r: -r['ipSAE']['10'])
print(f"scored {len(rows)}")
for r in rows[:12]:
    print(f"  {r['id'].replace('_run__','/'):<40} len={r['length']:>4} "
          f"ipSAE10={r['ipSAE']['10']:.4f} ipSAE15={r['ipSAE']['15']:.4f} ipTM={r['global_ipTM']:.3f}")
nz = [r for r in rows if r['ipSAE']['10'] > 0.01]
print(f"non-zero(>0.01): {len(nz)}/{len(rows)}")
PY
