from pathlib import Path
import re,subprocess,sys
import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis

work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parents[1]/'two-track-surface-direction-20261126'))
import common as c

state=c.read(work/'archive-state.json')
assert state['stage']=='complete'
plan=c.read(work/'archive-plan.json')
qualified=state['qualified']
put=work/'qualified-properties'
put.mkdir(exist_ok=True)
if not qualified:
    c.dump(put/'summary.json',[])
    raise SystemExit(0)
seeds=[plan['screen_seed'],*plan['holdout_seeds']]
template=c.evaluations/'tl1a-rfd4-comparison-20261125/fixed_2'
base=(template/'graft.py').read_text().replace('[46,54]',repr(seeds))
source=c.previous/'diagnostics/archive-diagnostics.py'
scope={'__file__':str(source)}
exec(compile(source.read_text().split('\nif __name__',1)[0],str(source),'exec'),scope)
rows=[]
for cid in qualified:
    destination=put/cid
    destination.mkdir(exist_ok=True)
    paths={n:str(work/'archive-complex/inference'/f'seed{n}'/cid/'model.pdb') for n in seeds}
    text=re.sub(r'(?m)^    source=Path\(.*$', '    source=Path('+repr(paths)+'[seed])',base)
    for name in ('4BYH','3SGK','5FJI','6ZR4'):
        link=destination/(name+'.pdb')
        if not link.exists():link.symlink_to(template/link.name)
    script=destination/'graft.py'
    script.write_text(text)
    with (destination/'graft.log').open('a') as log:
        subprocess.run([sys.executable,str(script)],cwd=destination,stdout=log,stderr=subprocess.STDOUT,check=True)
    checked=[]
    for seed,path in paths.items():
        model=c.load_model(Path(path))
        binder=np.array([a.coord for a in model['D'].get_atoms() if a.element not in ('H','D')])
        props=scope['sasa'](model)[0]['isolated_binder']
        reference=c.read(destination/f'expanded-seed{seed}-joint.json')
        grafts=reference.get('representatives',{})
        compatible=set(grafts)==set('ABC') and all(not (x['binder_clashes'] or x['target_clashes']) for x in grafts.values())
        sites={n:{ch:float(np.linalg.norm(binder-model[ch][n-71]['ND2'].coord,axis=1).min()) for ch in 'ABC'} for n in (133,229)}
        tags={ch:float(np.linalg.norm(binder-model[ch][1]['N'].coord,axis=1).min()) for ch in 'ABC'}
        seq=c.seq(model['D'])
        seq_properties=ProteinAnalysis(seq)
        checked.append(dict(seed=seed,hydrophobic_sasa_pct=props['hydrophobic_pct'],
                            residue_patch_area_A2=(props['largest_patch'] or {}).get('area_A2',0.),
                            net_charge_pH7_4=seq_properties.charge_at_pH(7.4),
                            instability_proxy=seq_properties.instability_index(),
                            reference_N133_geometry_compatible=compatible,attachment_distances_A=sites,
                            Nterminal_tag_anchors_A=tags,new_binder_sequons=[r.start()+1 for r in re.finditer('N[^P][ST]',seq)]))
    rows.append(dict(candidate=cid,checks=checked,novelty_still_requires_review=True))
c.dump(put/'summary.json',rows)
