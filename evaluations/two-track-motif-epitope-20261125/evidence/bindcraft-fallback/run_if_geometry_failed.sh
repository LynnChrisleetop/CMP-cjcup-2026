#!/usr/bin/env bash
set -euo pipefail
if [[ "$#" != 1 || "$1" != "--geometry-failed" ]]; then
    printf '%s\n' 'Requires the recorded RFD motif geometry failure decision and --geometry-failed.' >&2
    exit 64
fi
here=$(cd -- "$(dirname -- "$0")" && pwd)
opt=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt
for arg in target.json bounded-advanced.json bindcraft-bounded.py; do
    test -s "$here/$arg"
done
exec 9>"$here/bindcraft-gpu.lock"
flock -n 9
if [[ -e "$here/design-run" || -e "$here/gpu-run.log" ]]; then
    printf '%s\n' 'A previous fallback run has artifacts. Review those before scheduling another.' >&2
    exit 65
fi
export PYTHONPATH="$opt/BindCraft"
export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$here/mpl"
export JAX_PLATFORMS=cuda
"$opt/bindcraft-env/bin/python" -c 'import jax; assert any(d.platform == "gpu" for d in jax.devices())'
cd "$here"
exec "$opt/bindcraft-env/bin/python" -u "$here/bindcraft-bounded.py" \
    --settings "$here/target.json" \
    --advanced "$here/bounded-advanced.json" \
    --filters "$opt/BindCraft/settings_filters/default_filters.json" > "$here/gpu-run.log" 2>&1
