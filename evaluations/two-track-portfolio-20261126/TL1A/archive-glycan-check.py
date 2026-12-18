from pathlib import Path
import json,re,subprocess,sys
import numpy as np

work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parents[1]/'two-track-surface-direction-20261126'))
import common as c
candidate='alt80_L78N'
archive=work/'archive-complex/inference'
input_seeds=[int(x) for x in sys.argv[1:]]
assert input_seeds
root=work/'archive-glycan-audit'
root.mkdir(exist_ok=True)
locations={seed:str((archive/f'seed{seed}'/candidate/'model.pdb').resolve()) for seed in input_seeds}
assert all(Path(x).is_file() for x in locations.values())
template=c.evaluations/'tl1a-rfd4-comparison-20261125/fixed_2'
code=(template/'graft.py').read_text().replace('[46,54]',repr(input_seeds))
code=re.sub(r'(?m)^    source=Path\(.*$', '    source=Path('+repr(locations)+'[seed])',code)
for label in ('4BYH','3SGK','5FJI','6ZR4'):
    p=root/(label+'.pdb')
    if not p.exists():
        p.symlink_to((template/p.name).resolve())
graft=root/'graft.py'
graft.write_text(code)
with (root/'graft.log').open('a') as log:
    subprocess.run([sys.executable,str(graft)],cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
rows=[]
for seed in input_seeds:
    model=c.load_model(Path(locations[seed]))
    b=np.array([atom.coord for atom in model['D'].get_atoms() if atom.element not in ('H','D')])
    joint=c.read(root/f'expanded-seed{seed}-joint.json')
    selected=joint.get('representatives',{})
    matches=set(selected)==set('ABC') and all(r['binder_clashes']==0 and r['target_clashes']==0 for r in selected.values())
    proxies={str(uni):{k:float(np.linalg.norm(b-model[k][uni-71]['ND2'].coord,axis=1).min())
             for k in 'ABC'} for uni in (133,229)}
    tag={k:float(np.linalg.norm(b-model[k][1]['N'].coord,axis=1).min()) for k in 'ABC'}
    rows.append(dict(seed=seed,candidate=candidate,full_compatibility_under_N133_reference_model=matches,
                     attachment_distances_A=proxies,N_terminal_tag_anchor_distances_A=tag,
                     N229_within_10_A=[chain for chain,d in proxies['229'].items() if d<10],
                     explicit_joint_evidence=str(root/f'expanded-seed{seed}-joint.json'),model=locations[seed]))
filename='archive-glycan-results-'+'-'.join(map(str,input_seeds))+'.json'
c.dump(work/filename,rows)
for row in rows:
    print(row)
