#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
p="$(cat TL1A/finalizer.pid)"
while [[ -r /proc/$p/stat && "$(awk '{print $3}' "/proc/$p/stat" 2>/dev/null || :)" != Z ]]; do
  sleep 10
done
test -s TL1A/branch-summary.json
(cd TL1A && sha256sum -c --quiet SHA256SUMS)
python3 update-evaluations.py --branch TL1A > ledger-tl1a-preflight.json
python3 update-evaluations.py --branch TL1A --apply > ledger-tl1a-apply.json
python3 update-evaluations.py --branch TL1A > ledger-tl1a-postcheck.json
python3 - <<'PY'
import json
assert not json.load(open('ledger-tl1a-postcheck.json'))['new_evaluations']
PY
