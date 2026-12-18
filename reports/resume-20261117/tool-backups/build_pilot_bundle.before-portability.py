#!/usr/bin/env python3
"""Build a self-checking input bundle; no upload and no GPU submission."""
import argparse,hashlib,json,shutil,tarfile
from pathlib import Path
import sys
sys.path.insert(0,'/personal/DPcompetition/changjiang-cup-2026/tools')
from validate_inputs import validate
def build(root,out):
    result=validate(root)
    if result['errors']: raise ValueError(result['errors'])
    if out.exists(): raise FileExistsError(out)
    out.mkdir(parents=True)
    sources={
        '2RE9_assembly_ABC.pdb':'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb',
        'settings.json':'configs/generation/TL1A_pilot.settings.json',
        'advanced.json':'configs/generation/TL1A_pilot.advanced.json',
        'filters.json':'configs/generation/default_filters.json',
        'source-lock.json':'configs/environments/bindcraft-source-lock.json',
        'preflight_bindcraft.py':'tools/preflight_bindcraft.py',
        'run_bounded_bindcraft.py':'tools/run_bounded_bindcraft.py',
    }
    for dest,src in sources.items(): shutil.copy2(root/src,out/dest)
    (out/'input-validation.json').write_text(json.dumps(result,indent=2)+'\n')
    (out/'run.sh').write_text("""#!/usr/bin/env bash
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
timeout --signal=TERM --kill-after=60s 2h "$PYTHON" -u "$BUNDLE/run_bounded_bindcraft.py" --source "$BC_SOURCE" --lock "$BUNDLE/source-lock.json" --max-attempts 2 --settings "$OUT/settings.runtime.json" --filters "$BUNDLE/filters.json" --advanced "$OUT/advanced.runtime.json" 2>&1 | tee "$OUT/design.log"
rc=${PIPESTATUS[0]}
set -e
printf '%s\\n' "$rc" > "$OUT/exit_code.txt"
exit "$rc"
""")
    (out/'README.md').write_text("""# TL1A CPU-prepared pilot
Not submitted. Requires a compatible installed BindCraft environment and complete AF2 weights.
Run: BC_SOURCE=/path/to/locked/BindCraft BC_PYTHON=/path/to/env/bin/python BC_PARAMS=/path/to/params BC_OUTPUT=/trisol/output/new-run bash run.sh
Hard limit: 2 design-loop attempts, 2-hour wall clock. Accepted-design goal: 1.
Inputs retain the original 2RE9 A/B/C coordinates and author numbering 17-180.
Hotspots A35-A39 are an exploratory hypothesis, not a validated biological epitope.
The wrapper does not change upstream source on disk. It verifies the entrypoint hash and injects the hard attempt cap in memory.
An exit code of zero or reaching the attempt cap does not mean an accepted binder exists; inspect design outputs.
This bundle is a new local artifact; it is NOT the previously uploaded dataset version 1.
""")
    entries=[]
    for f in sorted(out.iterdir()):
        if f.is_file(): entries.append(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name)
    (out/'SHA256SUMS').write_text('\n'.join(entries)+'\n')
    archive=out.with_suffix('.tar.gz')
    with tarfile.open(archive,'w:gz') as t: t.add(out,arcname=out.name)
    print(archive,hashlib.sha256(archive.read_bytes()).hexdigest())
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('--out',type=Path,required=True); x=a.parse_args()
    build(Path('/personal/DPcompetition/changjiang-cup-2026'),x.out.resolve())
