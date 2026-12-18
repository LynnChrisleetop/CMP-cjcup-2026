from pathlib import Path
import collections,hashlib,json
w=Path(__file__).resolve().parent
def read(p,default):
 return json.loads((w/p).read_text()) if (w/p).is_file() else default
routes={}
for route in ('fixed-backbone','alternate','tail-contrast'):
 decisions=read(route+'/decisions.json',{})
 if decisions.get('stage')!='complete':raise RuntimeError(route+' not terminal')
 proposals=read(route+'/ledger-proposals.json',[])
 folds=read(route+'/monomer/results.json',{})
 records=read(route+'/model-records.json',[])
 obs=[dict(x,absolute_scores=next(y['scores'] for y in records if y['id']==x['candidate'] and y['seed']==x['seed'])) for x in decisions.get('observations',[])]
 routes[route]=dict(proposals=len(proposals),generated_structural_families=len(set(x['backbone'] for x in proposals)),geometry_pass=sum(x.get('geometry_pass') is True for x in proposals),
   geometry_reasons=dict(collections.Counter(y for x in proposals for y in x.get('rejection_reasons',[]))),monomer_pass=sum(x['passed'] for x in folds.values()),monomer=folds,
   ran_seeds=decisions.get('ran_seeds',[]),qualified=decisions.get('qualified',[]),observations=obs)
bundle=dict(status='complete',routes=routes,atomic_patch_method='Fixed physical atom-SASA 4/5/6 Å graph crosscheck; prior residue-graph area is threshold sensitive',previous_raw_legacy_score_excluded=True,official_profile_verified=False,uploaded=False,submitted=False)
(w/'branch-summary.json').write_text(json.dumps(bundle,indent=2)+'\n')
keep=['branch-summary.json','atomic-patch-audit.json','property-and-interface-audit.json','fixed-backbone/pose-deviation-audit.json',
       'fixed-backbone/dual-motif-full-reproduction.json','alternate/stage-counts.json','alternate/geometry.json','alternate/geometry-plan.json','tail-contrast/mechanistic-preregistration.json','tail-contrast/independent-risk-audit.json']
for route in routes:
 keep.extend(f'{route}/{name}' for name in ('decisions.json','evaluation-state.json','model-records.json','monomer/results.json','ledger-proposals.json')
             if (w/route/name).is_file())
(w/'BRANCH-SHA256SUMS').write_text(''.join(f'{hashlib.sha256((w/f).read_bytes()).hexdigest()}  {f}\n' for f in keep))
print(json.dumps({k:dict(proposals=v['proposals'],geometry_pass=v['geometry_pass'],monomer_pass=v['monomer_pass'],qualified=len(v['qualified'])) for k,v in routes.items()}))
