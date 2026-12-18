#!/usr/bin/env bash
# Generate and clean an MSA for an arbitrary query FASTA.
# usage: build_msa.sh <query.fasta> <out_dir> [threads] [max_rows]
# Paths are resolved to absolute before any cd, so relative inputs keep working.
set -euo pipefail

QUERY=$(realpath "$1")
OUT=$(realpath -m "$2")
THREADS=${3:-64}
MAX_ROWS=${4:-1024}

DB=/pyg-vepfs/public/database/datasets/msaserver_data/uniref30_2302_db
MMSEQS=/pyg-vepfs/public/pyg-compute-service/openfold/mmseqs/bin/mmseqs
CUP=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
CLEAN="$CUP/tools/tnfa/clean_a3m.py"
PY=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python

[ -f "$QUERY" ] || { echo "query not found: $QUERY" >&2; exit 2; }

mkdir -p "$OUT"
cd "$OUT"
status() { printf '%s %s\n' "$(date -Is)" "$*" >> status.log; }
status "start query=$QUERY"

"$MMSEQS" createdb "$QUERY" queryDB > createdb.log 2>&1
[ -s queryDB ] || { status "createdb FAILED"; tail -5 createdb.log >> status.log; exit 3; }
status "createdb done"

"$MMSEQS" search queryDB "$DB" resultDB tmp \
  --threads "$THREADS" -s 7 --max-seqs 10000 -e 1e-3 \
  --db-load-mode 2 >> search.log 2>&1
status "search done"

"$MMSEQS" result2msa queryDB "$DB" resultDB raw.a3m \
  --msa-format-mode 6 --threads "$THREADS" --db-load-mode 2 >> msa.log 2>&1
status "result2msa done"

"$PY" "$CLEAN" raw.a3m target_clean.a3m --max-rows "$MAX_ROWS" >> clean.log 2>&1
status "clean done"
tail -6 clean.log >> status.log
status "complete"
