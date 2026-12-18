#!/usr/bin/env bash
# Generate an MSA for the 157 aa TNF-alpha official target sequence.
# Single-database uniref30_2302 search (same class of pipeline as ColabFold's
# uniref-only branch). Row order is preserved so the query stays first.
set -euo pipefail

ROOT=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
OUT="$ROOT/runs/TNFA/msa-20261128"
DB=/pyg-vepfs/public/database/datasets/msaserver_data/uniref30_2302_db
MMSEQS=/pyg-vepfs/public/pyg-compute-service/openfold/mmseqs/bin/mmseqs
THREADS=64
MAX_SEQS=10000

mkdir -p "$OUT"
cd "$OUT"

status() { printf '%s %s\n' "$(date -Is)" "$*" >> status.log; }

status "start"

# 1. query database
"$MMSEQS" createdb "$ROOT/targets/TNFA/official_human.fasta" queryDB > createdb.log 2>&1
status "createdb done"

# 2. search
"$MMSEQS" search queryDB "$DB" resultDB tmp \
  --threads "$THREADS" -s 7 --max-seqs "$MAX_SEQS" -e 1e-3 \
  --db-load-mode 2 >> search.log 2>&1
status "search done"

# 3. a3m
"$MMSEQS" result2msa queryDB "$DB" resultDB uniref.a3m \
  --msa-format-mode 6 --threads "$THREADS" --db-load-mode 2 >> msa.log 2>&1
status "result2msa done"

# 4. cap depth at 1024 rows (query + 1023 hits), same cap used by the
#    TL1A calibration run so cross-track comparisons stay like-for-like.
python3 - <<'PY'
from pathlib import Path
src = Path('uniref.a3m')
dst = Path('target.a3m')
lines = src.read_text().splitlines()
assert lines and lines[0].startswith('>'), lines[:1]
# a3m records: header line followed by sequence lines until next header
records, cur = [], None
for line in lines:
    if line.startswith('>'):
        if cur is not None:
            records.append(cur)
        cur = [line]
    elif cur is not None:
        cur.append(line)
if cur is not None:
    records.append(cur)
kept = records[:1024]
dst.write_text('\n'.join('\n'.join(r) for r in kept) + '\n')
print(f'total_records={len(records)} kept={len(kept)}')
PY
status "capped"

wc -l target.a3m >> status.log
status "complete"
