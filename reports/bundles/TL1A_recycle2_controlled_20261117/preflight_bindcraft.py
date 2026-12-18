#!/usr/bin/env python3
"""Run inside the final execution environment; imports do not run a design."""
import argparse,importlib,json,os,subprocess,sys
from pathlib import Path
p=argparse.ArgumentParser(); p.add_argument('--source',type=Path,required=True); p.add_argument('--params',type=Path,required=True); p.add_argument('--require-gpu',action='store_true'); a=p.parse_args()
errors=[]; versions={}
for name in ['numpy','pandas','scipy','matplotlib','Bio','jax','jaxlib','pyrosetta','colabdesign','pdbfixer','seaborn']:
    try:
        m=importlib.import_module(name); versions[name]=str(getattr(m,'__version__','imported'))
    except Exception as e: errors.append(name+': '+str(e))
for f in [a.source/'bindcraft.py',a.source/'functions/dssp',a.source/'functions/DAlphaBall.gcc']:
    if not f.is_file(): errors.append('missing '+str(f))
    elif f.name!='bindcraft.py' and not os.access(f,os.X_OK): errors.append('not executable '+str(f))
for binary in [a.source/'functions/dssp',a.source/'functions/DAlphaBall.gcc']:
    if binary.is_file():
        try:
            result=subprocess.run(['ldd',str(binary)],capture_output=True,text=True,timeout=15)
            if 'not found' in result.stdout+result.stderr: errors.append('Missing shared library: '+str(binary)+' '+result.stdout.strip())
        except (OSError,subprocess.TimeoutExpired) as e: errors.append('Cannot verify binary libraries: '+str(e))
for i in range(1,6):
    for suffix in ['ptm','multimer_v3']:
        f=a.params/('params_model_'+str(i)+'_'+suffix+'.npz')
        if not f.is_file() or f.stat().st_size<1000000: errors.append('missing/truncated '+str(f))
devices=[]
if 'jax' in versions:
    try:
        import jax
        devices=[{'platform':d.platform,'kind':d.device_kind} for d in jax.devices()]
        if a.require_gpu and not any(d['platform']=='gpu' for d in devices): errors.append('No JAX GPU backend')
    except Exception as e: errors.append('JAX backend: '+str(e))
if not errors:
    try:
        subprocess.run([sys.executable,'-c','import functions'],cwd=a.source,check=True,timeout=120)
    except Exception as e: errors.append('BindCraft functions import: '+str(e))
print(json.dumps({'status':'pass' if not errors else 'fail','python':sys.version,'versions':versions,'devices':devices,'errors':errors},indent=2))
sys.exit(bool(errors))
