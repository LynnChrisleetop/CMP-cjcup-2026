from pathlib import Path
import argparse
import ast
import hashlib
import json
import os
import subprocess
import time

work=Path(__file__).resolve().parent
project=work.parents[3]
prior=project/'evaluations/tl1a-pxdesign-20261123'
protocol=json.loads((work/'alternate-preregister.json').read_text())
assets=prior/'source/release_data'

def put(filename,value):
    path=work/filename
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n')
    tmp.replace(path)

def config():
    source=ast.parse((prior/'launch-fast.py').read_text())
    assigns={x.targets[0].id:x.value for x in source.body
             if isinstance(x,ast.Assign) and isinstance(x.targets[0],ast.Name)}
    cmd=ast.literal_eval(assigns['args'])
    metadata=ast.literal_eval(next(x.value for x in assigns['env'].keywords if x.arg is None))
    cmd[cmd.index('-i')+1]=str(work/'pilot.json')
    cmd[cmd.index('-o')+1]=str(work/'pxdesign-raw')
    cmd[cmd.index('--N_sample')+1]=str(protocol['samples_per_arm'])
    cmd+=['--seeds',str(protocol['diffusion_seed'])]
    metadata.update({'PYTHONDONTWRITEBYTECODE':'1','HF_HUB_OFFLINE':'1',
                     'TRANSFORMERS_OFFLINE':'1','OMP_NUM_THREADS':'4'})
    path_items=metadata['PYTHONPATH'].split(os.pathsep)
    assert all(Path(i).is_dir() for i in path_items), [x for x in path_items if not Path(x).is_dir()]
    ev=dict(os.environ,**metadata)
    expected=[assets/'checkpoint/pxdesign_v0.1.0.pt']
    expected += [assets/'ccd_cache'/x for x in ('components.v20240608.cif','components.v20240608.cif.rdkit_mol.pkl','clusters-by-entity-40.txt')]
    assert all(x.stat().st_size > 1_000_000 for x in expected)
    assert Path(cmd[0]).is_file()
    return cmd,ev,expected

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--check-only',action='store_true')
    args=cli.parse_args()
    cmd,env,expected=config()
    if args.check_only:
        with (work/'pxdesign-preflight.log').open('w') as log:
            subprocess.run(cmd[:4]+['--help'],cwd=prior/'source',
                           env=dict(env,CUDA_VISIBLE_DEVICES=''),
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        raw=expected[0]
        with raw.open('rb') as f:
            digest=hashlib.file_digest(f,'sha256').hexdigest()
        put('pxdesign-preflight.json',{'stage':'ready','core_checkpoint':str(raw),
                                      'core_checkpoint_sha256':digest,'assets':{str(x):x.stat().st_size for x in expected},
                                      'argument_vector':cmd})
        return
    staged=work/'pxdesign-preflight.json'
    assert staged.is_file() and json.loads(staged.read_text())['argument_vector']==cmd
    min_expected=protocol['samples_per_arm']*len(protocol['arms'])
    def outputs():
        return sorted((work/'pxdesign-raw').rglob('*_sample_*.cif'))
    if (work/'PX-GENERATION-COMPLETE').exists() and len(outputs())==min_expected:
        return
    put('generation-state.json',{'stage':'running','method':'PXDesign','minimum_expected_files':min_expected})
    start=time.monotonic()
    try:
        with (work/'pxdesign.log').open('a') as log:
            subprocess.run(cmd,cwd=prior/'source',env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        files=outputs()
        if len(files)!=min_expected:
            raise RuntimeError(f'{len(files)} PXDesign samples instead of {min_expected}')
        put('generation-state.json',{'stage':'complete','method':'PXDesign','raw_backbones':len(files),
                                    'wall_s':time.monotonic()-start,'files':[str(x) for x in files]})
        (work/'PX-GENERATION-COMPLETE').touch()
    except (RuntimeError,subprocess.CalledProcessError) as err:
        put('generation-state.json',{'stage':'technical_failed','method':'PXDesign','error':str(err),
                                     'raw_backbones':len(outputs()),'wall_s':time.monotonic()-start})
        raise

if __name__=='__main__':
    main()

