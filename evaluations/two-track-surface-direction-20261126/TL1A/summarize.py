from pathlib import Path
import hashlib,json
w=Path(__file__).resolve().parent
p=w/'property-pair'
def get(f,d=None):return json.loads(f.read_text()) if f.is_file() else d
state=get(p/'evaluation-state.json',{})
assert state.get('stage')=='complete',state
obs=get(p/'observations.json',[])
models={ (r['id'],r['seed']):r for r in get(p/'model-records.json',[]) }
mono=get(p/'monomer/results.json',{})
decisions=get(p/'decisions.json',{})
proof=get(w/'selection-audit.json',{})
atomic=get(p/'atom-surface-evidence.json',[])
control=proof['control']

def protocol_at_seed(seed):
    directory=p/'inference'/f'seed{seed}'
    results={entry.parent.name:get(entry,{}) for entry in sorted(directory.glob('*/result.json'))}
    fields=('seed','samples','loops','sampling_steps','executed_sampling_steps','protocol','msa_sha256','target_msa_rows','binder_msa','templates','precision','gpu','peak_gpu_gib')
    return {identifier:{key:log[key] for key in fields if key in log} for identifier,log in results.items()}
rows=[]
for a in obs:
 seed=a['seed'];cid=a['candidate']
 scores={x:models[(x,seed)]['scores'] for x in (cid,control,'tl_prospective_fixed_2')}
 atom=next(x for x in atomic if (x['candidate'],x['seed'])==(cid,seed))
 rows.append(dict(candidate=cid,seed=seed,scores=scores,score_delta_vs_tail72=a['delta'],pose=a['pose_to_source'],
   repeat_pose=a['pose_to_screen'],hard_overlaps=a['hard_overlaps'],props=a['candidate_props'],parent_props=a['parent_props'],
   matched_atom_patch_delta_A2=atom['delta_atomic_patch_A2'],decision_lanes=a['remaining_lanes']))
summary=dict(stage='complete',control=control,comparators=[control,'tl_prospective_fixed_2'],source_exposed_patch='Archived native unrelaxed tail72, seeds72–74',
 variant_count=len(get(p/'panel.json')),monomer_pass=sum(bool(q['passed']) for q in mono.values()),ran_seeds=decisions.get('ran_seeds',[]),
 qualified=decisions.get('qualified',[]),seed75_overlap_audit=get(p/'seed75-overlap-audit.json',{}),effective_protocol={seed:protocol_at_seed(seed) for seed in decisions.get('ran_seeds',[])},table=rows,native_conformer_limitations='Graph deletions only select a hypothesis; observed refolds determine disposition.',uploaded=False,submitted=False)
(w/'branch-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
files=['branch-summary.json','selection-audit.json','position-audit.json','property-pair/decisions.json','property-pair/evaluation-state.json','property-pair/atom-surface-evidence.json','property-pair/monomer/results.json','property-pair/ledger-proposals.json','overlaps.py','property-pair/seed75-overlap-audit.json']
for s in ('model-records.json','observations.json','gpu-events.jsonl'):
 if (p/s).is_file():files.append('property-pair/'+s)
(w/'BRANCH-SHA256SUMS').write_text(''.join(f"{hashlib.sha256((w/f).read_bytes()).hexdigest()}  {f}\n" for f in files))
print(json.dumps({k:summary[k] for k in ('stage','variant_count','monomer_pass','ran_seeds','qualified')}))
