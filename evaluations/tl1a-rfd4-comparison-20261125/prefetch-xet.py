from huggingface_hub import snapshot_download
from pathlib import Path
r=Path.cwd()
p=snapshot_download('nvidia/RFD4-Proteina',revision='5ec66c399bf0b48727ab24e6b298dcf33864fa07',allow_patterns=['config.json','model.safetensors'])
(r/'hf-xet-snapshot.txt').write_text(p)
