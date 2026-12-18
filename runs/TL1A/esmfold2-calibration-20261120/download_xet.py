from huggingface_hub import snapshot_download
from pathlib import Path
r=Path(__file__).resolve().parent
print(snapshot_download('biohub/ESMFold2',revision='69869f737beffec5294845ede23db5fc0b4f509e',allow_patterns=['*.safetensors','*.json','ccd.pkl'],local_dir=r/'weights-xet',max_workers=4),flush=True)
