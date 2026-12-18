#!/usr/bin/env bash
set -u
cd "$(dirname "$0")"
get() {
  local output="$1" source="$2"
  if curl --fail --silent --show-error --location --connect-timeout 10 --max-time 45 -o "$output.tmp" "$source"; then
    mv "$output.tmp" "$output"
    printf '%s\t%s\t%s\n' "$output" "$source" "downloaded"
  else
    printf '%s\t%s\t%s\n' "$output" "$source" "failed"
  fi
}
get public/rfdiff-sequences.fasta 'https://raw.githubusercontent.com/adaptyvbio/rfdiff_il7ra/main/original_data/IL7Ra_binders_sequences.fasta' &
get public/rfdiff-screening.csv 'https://raw.githubusercontent.com/adaptyvbio/rfdiff_il7ra/main/original_data/IL7Ra_binders_screening_results.csv' &
get public/cao-7OPB.fasta 'https://www.rcsb.org/fasta/entry/7OPB/display' &
get public/maksymenko-s3-list.xml 'https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC12412469' &
get public/maksymenko-pmc.pdf 'https://pmc.ncbi.nlm.nih.gov/articles/instance/12412469/bin/advs70607-sup-0001-SuppMat.pdf' &
get public/maksymenko-wiley.pdf 'https://advanced.onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Fadvs.202502015&file=advs70607-sup-0001-SuppMat.pdf' &
get public/maksymenko-pmc-oa.xml 'https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC12412469' &
wait
