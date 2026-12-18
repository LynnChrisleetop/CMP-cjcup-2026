import pathlib,subprocess,json,concurrent.futures
r=pathlib.Path(__file__).resolve().parent
def fetch(item):
 name,size=item
 dest=r/'weights'/name
 if dest.exists() and dest.stat().st_size==size:return
 tmp=dest.with_suffix(dest.suffix+'.part')
 subprocess.run(['curl','-fL','--connect-timeout','15','--retry','4','--retry-delay','2','--max-time','1800','-C','-','-o',str(tmp),'https://huggingface.co/biohub/ESMFold2/resolve/69869f737beffec5294845ede23db5fc0b4f509e/'+name],check=True)
 assert tmp.stat().st_size==size
 tmp.replace(dest)
 print('verified size',name,size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:list(pool.map(fetch,json.loads((r/'weights-files.json').read_text())))
