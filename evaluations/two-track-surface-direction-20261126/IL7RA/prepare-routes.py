import json,copy,math,shutil
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent
old=p.parents[1]/'two-track-dual-glycan-20261126/IL7RA/route-a'
audit=json.loads((p/'whole-binder-audit.json').read_text())
samples=audit['successful']
def j(a,b):
    a,b=set(a),set(b)
    return len(a&b)/max(1,len(a|b))
samples.sort(key=lambda t:(-len(t['frames']),-sum(a['clearance_A']>=1.5 for a in t['aux_approach_checks']),
                            -t['geometry']['binder_backbone_burial_A2'],t['id']))
a=next((q for q in samples if abs(q['tilt_deg'])>=25 and q['closest_prior_approach_cos']<=.95),None)
b=next((q for q in samples if a is None or j(q['footprint'],a['footprint'])<=.2),None)
selected={k:q for k,q in [('tangent',a),('new-footprint',b)] if q is not None}
for n,(name,q) in enumerate(selected.items()):
 d=p/name;d.mkdir(exist_ok=True)
 for k in ('public','conformers'):
  dest=d/k
  if not dest.exists():dest.symlink_to((old/k).resolve(),target_is_directory=True)
 for file in ('collect-px.py','launch-px.py','finish.py'):shutil.copy2(old/file,d/file)
 conf=json.loads((old/'alternate-preregister.json').read_text())
 conf['patch']=q['patch'];conf['alignment_core_uniprot']=list(range(30,101) if q['patch']['domain']=='D1' else range(130,206))
 conf['diffusion_seed']=752151;conf['samples_per_arm']=2
 conf['placement_validation']=dict(mode='unconstrained generation, validate full approach by home-frame binder centroid',
  direction=q['orientation_axis'],anchor_center=q['patch']['center'],minimum_cosine=.866)
 (d/'alternate-preregister.json').write_text(json.dumps(conf,indent=2)+'\n')
 shutil.copy2(old/'surface-audit.json',d/'surface-audit.json')
 gp=d/'collect-px.py';s=gp.read_text().replace("il7ra_px72_0_",f"il7ra_px75_{n}_").replace("selected=best[:2]","selected=best[:1]")
 s=s.replace("    if len(consistent)<3:", """    where=preregister['placement_validation']
    axis=ca(original['D']).mean(0)-np.asarray(where['anchor_center'])
    cos=float((axis/np.linalg.norm(axis))@np.asarray(where['direction']))
    datum['planned_approach_cosine']=cos
    if cos<where['minimum_cosine']:reason.append('whole_binder_approach_not_recovered')
    if len(consistent)<3:""")
 gp.write_text(s)
 spec=[{'name':'lead','condition':{'structure_file':str(d/'conformers/lead62.pdb'),'filter':{'chain_id':['A'],'crop':{}},'msa':{}},
    'hotspot':{'A':[i-20 for i in q['patch']['anchors_uniprot']]},'generation':[{'type':'protein','length':77,'count':1}]}]
 (d/'pilot.json').write_text(json.dumps(spec,indent=2)+'\n')
(p/'selected-routes.json').write_text(json.dumps(selected,indent=2)+'\n')
print([(k,v['id'],v['patch']['anchors_uniprot'],v['patch']['domain']) for k,v in selected.items()])
