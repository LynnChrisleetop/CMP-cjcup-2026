set -euo pipefail
uv=/root/.local/bin/uv
export UV_CACHE_DIR="$PWD/uv-cache" UV_HTTP_TIMEOUT=60
src=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv
test -x "$PWD/rfd4-reuse/bin/python" || "$uv" venv --python "$src/bin/python" "$PWD/rfd4-reuse"
"$PWD/rfd4-reuse/bin/python" -c 'import torch; assert "+cu128" in torch.__version__; print(torch.__version__)'
printf 'torch==2.11.0+cu128\n' > rfd4-constraints.txt
"$uv" pip install --python "$PWD/rfd4-reuse/bin/python" --default-index https://pypi.org/simple/ -c rfd4-constraints.txt './RFD4-Proteina[all-cuda12]'
"$PWD/rfd4-reuse/bin/rfd4-generate" --help
touch RFD4_ENV_OK
