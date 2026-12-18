#!/usr/bin/env bash
# Sequential generation queue: one epitope at a time, larger batches.
# Skipping BoltzGen's own refold step means each design costs ~90 s / batch_size
# instead of ~5 min, so this queue is the volume workhorse while we evaluate
# whether a different generator is needed.
set -u
CUP=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
cd "$CUP"

BATCH=${BATCH:-4}
NUM=${NUM:-48}

for epi in face-1 face-2 face-3 rim-1; do
  OUT="runs/TNFA/design-20261128/${epi}-bulk"
  if [ -d "$OUT/intermediate_designs_inverse_folded" ] && \
     [ "$(find "$OUT/intermediate_designs_inverse_folded" -name '*.cif' 2>/dev/null | wc -l)" -ge "$NUM" ]; then
    echo "[$(date -Is)] skip $epi (already complete)"
    continue
  fi
  echo "[$(date -Is)] === $epi : $NUM designs, batch $BATCH ==="
  bash tools/tnfa/design_batch.sh \
    "runs/TNFA/design-20261128/specs_sasa/${epi}.yaml" \
    "$OUT" "$NUM" "$BATCH" 0 > "/tmp/bulk-${epi}.log" 2>&1
  RC=$?
  N=$(find "$OUT/intermediate_designs_inverse_folded" -name '*.cif' 2>/dev/null | wc -l)
  echo "[$(date -Is)] $epi done rc=$RC files=$N"
done
echo "[$(date -Is)] queue complete"
