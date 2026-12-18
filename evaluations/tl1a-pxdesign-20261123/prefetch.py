from pathlib import Path
import concurrent.futures,subprocess
w=Path(__file__).resolve().parent
s=w/'source/release_data'
base='https://pxdesign.tos-cn-beijing.volces.com/'
assets={f'release_data/{f}':s/'ccd_cache'/f for f in ('components.v20240608.cif','components.v20240608.cif.rdkit_mol.pkl','clusters-by-entity-40.txt')}
assets.update({f'release_model/{f}.pt':s/'checkpoint'/f'{f}.pt' for f in ('pxdesign_v0.1.0','protenix_base_default_v0.5.0','protenix_mini_default_v0.5.0','protenix_mini_tmpl_v0.5.0')})
def fetch(item):
 remote,p=item
 if p.exists():return
 p.parent.mkdir(parents=True,exist_ok=True)
 tmp=p.with_suffix(p.suffix+'.download')
 with (w/(p.name+'.curl.log')).open('w') as log:
  subprocess.run(['curl','-fL','--retry','2','--max-time','900',base+remote,'-o',str(tmp)],stdout=log,stderr=log,check=True)
 if not p.exists():tmp.replace(p)
 print(p.name,p.stat().st_size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 for _ in pool.map(fetch,assets.items()): pass
(w/'ASSETS_OK').touch()
