from portfolio_geometry import r,ev,read,save,evaluate,ca,similarity,load
from pathlib import Path
pilot=ev/'il7ra-independent-pilot-20261125'
variants=read(pilot/'selected.json')
folds=read(pilot/'fold-only/results.json')
groups=[[75,77,79],[158,159,161]]
localscores=read(pilot/'seed60-decision.json')['seed_scores']
refs=list((ev/'two-track-calibration-20261125/IL7RA-surface/inference/seed62').glob('*/model.pdb'))
positive=[p for p in refs if p.parent.name in ('il7_long_design_7_1','il7_boltz_independent_design_3_0','il7_independent_surface_f847376e8d')]
result=[]
for x in variants:
 cid=x['id']
 f=folds.get(cid,{})
 if not f.get('passed'):continue
 e=dict(id=cid,sequence=x['sequence'],native=x['source'],native_binder_chain=x['binder_chain'],
    alignment_core_uniprot=list(range(30,101))+list(range(130,206)),groups=groups,
    family=x['backbone'],cohort='blind_archive',previous_fold=f,
    previously_evaluated=any(cid in y for y in localscores.values()))
 q=evaluate(e)
 coords=ca(load(q['source'])['D'])
 q['backbone_comparison']={p.parent.name:similarity(coords,ca(load(p)['D'])) for p in positive}
 result.append(q)
 print(cid,q['previously_evaluated'],q['geometry_pass'],q['probe_frames']['raw']['hits'],q['multi_conformer_support'],
      q['geometry']['binder_backbone_burial_A2'],q['dual_glycan_pass'])
save(r/'archive-audit.json',result)
