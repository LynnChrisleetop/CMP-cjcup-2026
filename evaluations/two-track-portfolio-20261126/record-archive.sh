#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while :; do
    stage=$(python3 -c 'import json;print(json.load(open("TL1A/dispatch-status.json"))["stage"])' 2>/dev/null || :)
    case "$stage" in
        complete) break ;;
        gpu_released_archive_failed|gpu_released_archive_finalize_failed) exit 1 ;;
    esac
    sleep 10
done
python3 update-evaluations.py --branch TL1A > ledger-tl-archive-dry-run.json
python3 update-evaluations.py --branch TL1A --apply > ledger-tl-archive-apply.json
python3 update-evaluations.py --branch TL1A > ledger-tl-archive-verify.json
python3 -c 'import json; d=json.load(open("ledger-tl-archive-verify.json")); assert not d["new_evaluations"] and not d["new_candidates"]'
