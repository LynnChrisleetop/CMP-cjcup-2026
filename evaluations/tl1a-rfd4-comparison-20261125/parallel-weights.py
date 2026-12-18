from pathlib import Path
import subprocess,concurrent.futures,hashlib,os
w=Path.cwd();d=w/'rfd4-weights';tmp=d/'segments';tmp.mkdir(exist_ok=True)
url='https://huggingface.co/nvidia/RFD4-Proteina/resolve/5ec66c399bf0b48727ab24e6b298dcf33864fa07/model.safetensors'
length=1742660596
def get(i):
 lo=length*i//16; hi=length*(i+1)//16-1; f=tmp/str(i)
 if f.exists() and f.stat().st_size==hi-lo+1:return f
 subprocess.run(['curl','-fsSL','--retry','2','--max-time','600','--range',f'{lo}-{hi}',url+f'?segment={i}','-o',str(f)],check=True)
 assert f.stat().st_size==hi-lo+1,(i,f.stat().st_size,hi-lo+1)
 print('segment',i,flush=True)
 return f
with concurrent.futures.ThreadPoolExecutor(16) as ex:files=list(ex.map(get,range(16)))
h=hashlib.sha256();assembled=d/'model.safetensors.parallel'
with assembled.open('wb') as out:
 for f in files:
  with f.open('rb') as src:
   while chunk:=src.read(4*1024*1024):h.update(chunk);out.write(chunk)
assert h.hexdigest()=='5b549dd61adb2f6c6b5cb95bda13f40f5e31556b4e6c755edc0ca6f011c68fb0'
os.replace(assembled,d/'model.safetensors');(w/'RFD4_WEIGHTS_OK').touch()
