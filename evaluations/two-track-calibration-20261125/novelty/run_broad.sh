#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd -P)"
cd "$here"
archive="$here/../../../evaluations/TL1A/developability-novelty-v11-20261118"
mmseqs="$archive/tools/mmseqs/bin/mmseqs"
"$mmseqs" version > broad/mmseqs-version.txt
for db in pdb-proteins swissprot; do
  printf '%s %s started\n' "$(date -Is)" "$db" >> broad/status.txt
  "$mmseqs" easy-search queries/drafts.fasta "$archive/novelty/$db.fasta" "broad/$db.tmp.tsv" "broad/$db-work" \
    --threads 4 --split-memory-limit 8G -s 7.5 --max-seqs 5000 \
    --mask 0 --comp-bias-corr 0 -e 100 --alignment-mode 3 -a \
    --format-output 'query,target,fident,nident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits' \
    > "broad/$db.log" 2>&1
  mv "broad/$db.tmp.tsv" "broad/$db.tsv"
  printf '%s %s complete\n' "$(date -Is)" "$db" >> broad/status.txt
done
touch broad/COMPLETE
