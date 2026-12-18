#!/usr/bin/env bash
set -euo pipefail
BUNDLE="$(cd "$(dirname "$0")" && pwd)"
BC_SOURCE="${BC_SOURCE:-/app/BindCraft}"
BC_PARAMS="${BC_PARAMS:-$BC_SOURCE/params}"
PYTHON="${BC_PYTHON:-python}"
OUT="${BC_OUTPUT:-/trisol/output/cpu-prepared-pilot}"
ENV_PREFIX="$("$PYTHON" -c 'import sys; print(sys.prefix)')"
export PATH="$ENV_PREFIX/bin:$PATH"
export LD_LIBRARY_PATH="$ENV_PREFIX/lib:${LD_LIBRARY_PATH:-}"
cd "$BUNDLE"
sha256sum -c SHA256SUMS
mkdir -p "$OUT"
if [[ -e "$OUT/settings.runtime.json" ]]; then
  echo "Use a new output directory for each run." >&2; exit 2
fi
"$PYTHON" "$BUNDLE/preflight_bindcraft.py" --source "$BC_SOURCE" --params "$BC_PARAMS" --require-gpu > "$OUT/preflight.json"
"$PYTHON" - "$BUNDLE" "$OUT" "$BC_PARAMS" <<'PY'
import json,sys
from pathlib import Path
b,o,params=map(Path,sys.argv[1:])
s=json.loads((b/'settings.json').read_text()); s['starting_pdb']=str(b/'2RE9_assembly_ABC.pdb'); s['design_path']=str(o/'design')
a=json.loads((b/'advanced.json').read_text()); a['af_params_dir']=str(params)
(o/'settings.runtime.json').write_text(json.dumps(s,indent=2))
(o/'advanced.runtime.json').write_text(json.dumps(a,indent=2))
PY
cp "$BUNDLE/source-lock.json" "$OUT/"
cd "$BC_SOURCE"
set +e
timeout --signal=TERM --kill-after=60s 12h "$PYTHON" -u "$BUNDLE/run_bounded_bindcraft.py" --source "$BC_SOURCE" --lock "$BUNDLE/source-lock.json" --max-attempts 2 --settings "$OUT/settings.runtime.json" --filters "$BUNDLE/filters.json" --advanced "$OUT/advanced.runtime.json" 2>&1 | tee "$OUT/design.log"
rc=${PIPESTATUS[0]}
set -e
printf '%s\n' "$rc" > "$OUT/exit_code.txt"
exit "$rc"
