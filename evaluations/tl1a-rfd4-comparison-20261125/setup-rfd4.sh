set -euo pipefail
uv=/root/.local/bin/uv
export UV_CACHE_DIR="$PWD/uv-cache" UV_HTTP_TIMEOUT=120
"$uv" venv --python 3.12 "$PWD/rfd4-env"
"$uv" pip install --python "$PWD/rfd4-env/bin/python" --index https://download.pytorch.org/whl/cu128 'torch==2.11.0+cu128'
"$uv" pip install --python "$PWD/rfd4-env/bin/python" './RFD4-Proteina[all-cuda12]'
"$PWD/rfd4-env/bin/rfd4-generate" --help
touch RFD4_ENV_OK
