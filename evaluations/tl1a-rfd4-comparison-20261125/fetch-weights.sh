set -euo pipefail
url=https://huggingface.co/nvidia/RFD4-Proteina/resolve/5ec66c399bf0b48727ab24e6b298dcf33864fa07
for name in config.json model.safetensors; do
 curl -fL --retry 3 --max-time 1800 "$url/$name" -o "rfd4-weights/$name.part"
 mv "rfd4-weights/$name.part" "rfd4-weights/$name"
done
touch RFD4_WEIGHTS_OK
