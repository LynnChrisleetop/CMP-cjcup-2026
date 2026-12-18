#!/usr/bin/env bash
set -uo pipefail
cd -- "$(dirname -- "$0")"
phase="$1"
log="$2"
shift 2
mkdir -p "$(dirname -- "$log")"
printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$phase" started >> queue.tsv
"$@" > "$log" 2>&1
rc=$?
printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$phase" "$rc" >> queue.tsv
exit "$rc"
