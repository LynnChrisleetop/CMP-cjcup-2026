from collections import Counter
from pathlib import Path
from statistics import median
import hashlib
import json
import subprocess
import sys

work = Path(__file__).resolve().parent
eval_root = work.parents[1]
project = eval_root.parent
batch = work.parent.name
prior = eval_root / 'two-track-clash-pose-20261126/TL1A'
sys.path.insert(0,str(prior))
from geometry import observed

def read(name, default=None):
    path = work/name
    return json.loads(path.read_text()) if path.is_file() else default

def dump(name,value):
    path = work/name
    pending = path.with_suffix('.pending')
    pending.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    pending.replace(path)

def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()

def rel(path):
    return str(path.relative_to(project))

config = read('preregister.json')
policy = read('gate-policy.json')
state = read('state.json')
rows = read('model-records.json',[])
decision = read('checkpoint-decision.json')
subprocess.run([sys.executable,'-Bu',str(work/'full-atom/audit.py')],check=True)
chemical = read('full-atom/site-audit.json')['models']
focal_rule = policy['robust_severe_focal']
records = {}
overlap_count = Counter()
geometry = {}
validation = []
proposals = []
assets = [work/'preregister.json',work/'gate-policy.json']
metrics = ('best_pair_min','worst_pair_min','merged_min')
for row in rows:
    profile,seed,ident = row['profile'],row['seed'],row['id']
    directory = eval_root/row['source']
    records[(profile,seed,ident)] = row
    ancestors = [directory/name for name in ('result.json','model.pdb','model.cif',
                 'confidence-native.npz','schedule-trace.json','pair-summary.json')]
    artifacts = {rel(p):sha(p) for p in ancestors}
    assert artifacts[rel(directory/'model.pdb')] == row['model_sha256']
    assert artifacts[rel(directory/'confidence-native.npz')] == row['raw_confidence_sha256']
    assert row['config_sha256'] == sha(work/'preregister.json')
    actual = json.loads((directory/'result.json').read_text())
    assert actual['protocol']==profile and actual['seed']==seed and actual['msa_sha256']==config['target_msa_sha256']
    if 'aligned_pose' in row:
        aligned = row['aligned_pose']
        audit = observed(directory)
        labels = dict(zip('ABC',aligned['chain_map']))
        raw_clashes = [x for letter in 'ABC' for x in audit['chains'][letter]['hard_overlaps']]
        assert len(raw_clashes)==row['hard_overlaps']
        mapped_clashes = [(tuple(binder),(labels[chain],*target)) for binder,(chain,*target) in raw_clashes]
        if profile=='history' and aligned['target_rmsd_A']<=focal_rule['target_core_rmsd_A_max']:
            overlap_count.update(set(mapped_clashes))
        focal_chain = next(chain for chain,label in labels.items() if label=='B')
        site = chemical[f'{profile}_seed{seed}']['chains'][focal_chain]
        severe_dots = [d for d in site['site_probe_dots'] if d['type']==focal_rule['probe_type'] and
                       d['source'] in ('NH1','NH2') and d['target']=='OH' and
                       d['minimum_gap_A']<=focal_rule['probe_minimum_gap_A_at_most']]
        raw_focal_hard = site['min_N_to_O_A']<focal_rule['direct_N_O_A_strictly_below']
        geometry[f'{profile}:{seed}'] = dict(raw=audit,mapped_hard_overlaps=mapped_clashes,
            focal_raw_min_A=min(x['arg30_NH1_to_Tyr117_OH_A'] for x in audit['chains'].values()),
            predicted_asset=rel(directory/'model.pdb'),mapped_B_raw_chain=focal_chain,
            mapped_B_N_O_min_A=site['min_N_to_O_A'],mapped_B_raw_hard=raw_focal_hard,
            mapped_B_probe_severe=severe_dots,
            mapped_B_robust_severe=bool(raw_focal_hard or severe_dots) and aligned['target_rmsd_A']<=focal_rule['target_core_rmsd_A_max'])
    role = ('independent_holdout' if profile=='history' else 'schedule_sensitivity') if 'aligned_pose' in row else 'matched_control'
    summary = directory/'pair-summary.json'
    proposals.append(dict(evaluation_id=f'{batch}:TL1A:{profile}:{ident}:{seed}',
                         candidate_id=ident,evaluator_name='ESMFold2 and strict ipSAE_min',
                         evaluator_version=config['runtime_commit'],evaluation_role=role,seed=seed,status='completed',
                         summary_path=rel(summary),summary_sha256=artifacts[rel(summary)],config_path=rel(work/'preregister.json'),
                         notes=f'Inference profile {profile}. Independent paired tail72/fixed_2 design.',
                         artifacts=artifacts))
    assets.extend(ancestors)
    validation.append(dict(candidate=ident,seed=seed,profile=profile,summary=rel(summary)))
fixed,tail = config['ids']
paired = []
for profile,seed in config['matrix']:
    candidate = records.get((profile,seed,tail))
    reference = records.get((profile,seed,fixed))
    if not candidate or not reference:
        continue
    check = geometry[f'{profile}:{seed}']
    aligned = candidate['aligned_pose']
    paired.append(dict(profile=profile,seed=seed,tail72={k:candidate['scores'][k] for k in metrics},
                       fixed_2={k:reference['scores'][k] for k in metrics},
                       delta=candidate['score_deltas'],pose=dict(rmsd_A=aligned['binder_rmsd_A'],
                         jaccard=aligned['jaccard'],passes=aligned['passed'],chain_map=aligned['chain_map']),
                       focal_raw_min_A=check['focal_raw_min_A'],hard_overlap=candidate['hard_overlaps'],
                       mapped_B_N_O_min_A=check['mapped_B_N_O_min_A'],
                       mapped_B_raw_hard=check['mapped_B_raw_hard'],
                       mapped_B_robust_severe=check['mapped_B_robust_severe'],
                       control_hard_overlaps=reference['hard_overlaps']))
history = [a for a in paired if a['profile']=='history']
p=policy['promotion_history']
positives = sum(x['delta']['best_pair_min']>0 for x in history)
pose_pass = sum(x['pose']['passes'] for x in history)
medians = {k:median([x['delta'][k] for x in history]) if history else None for k in metrics}
agree = len(history)==p['comparison_count'] and medians['best_pair_min']>=p['median_paired_primary_delta_min'] and positives>=p['positive_pair_count_min'] and pose_pass>=p['pose_pass_count_min']
sentinel = (('D',30,'ARG','NH1'),('B',117,'TYR','OH'))
focal_events = [x for x in paired if sentinel in geometry[f"{x['profile']}:{x['seed']}"]['mapped_hard_overlaps']]
other_events = [x for x in paired if x['hard_overlap']]
robust_events = [x for x in paired if x['mapped_B_robust_severe']]
repeated = [dict(atom_pair=pair,count=n) for pair,n in overlap_count.items() if n>=2]
cross = []
for seed in policy['paper_seeds']:
    contrast = {x['profile']:x for x in paired if x['seed']==seed}
    if set(contrast)=={'history','paper_schedule'}:
        new,old=(contrast[name] for name in ('paper_schedule','history'))
        cross.append(dict(seed=seed,delta_sensitivity={k:new['delta'][k]-old['delta'][k] for k in metrics},
                          history_overlap=old['hard_overlap'],paper_overlap=new['hard_overlap'],
                          history_focal_A=old['focal_raw_min_A'],paper_focal_A=new['focal_raw_min_A']))
walltime = {}
for profile in ('history','paper_schedule'):
    log = work/profile/'gpu-events.jsonl'
    events = [json.loads(line) for line in log.read_text().splitlines()] if log.is_file() else []
    walltime[profile] = sum(x['wall_seconds'] for x in events)
summary = dict(stage=state, checkpoint_decision=decision, counts=dict(models=len(rows),paired=len(paired),history=len(history)),
               paired=paired, history_primary_statistics=dict(median_deltas=medians,positive_pairs=positives,
                      pose_pass=pose_pass,stable_score_and_pose_lead=agree), profile_sensitivity=cross,
               focal_hard_overlap_events=[(x['profile'],x['seed']) for x in focal_events],
               hard_overlap_events=[(x['profile'],x['seed']) for x in other_events],
               replicated_hard_sites_in_history=repeated, geometry_conditional=bool(other_events or robust_events),
               mapped_B_robust_severe_events=[(x['profile'],x['seed']) for x in robust_events],
               gpu_prediction_wall_seconds_by_profile=walltime, submitted=False, uploaded=False)
dump('atom-audit.json', geometry)
dump('branch-summary.json',summary)
dump('central-evaluation-proposals.json',proposals)
assets.extend(work/name for name in ('atom-audit.json','branch-summary.json','central-evaluation-proposals.json',
   'model-records.json','state.json','run.py','gate.py','finalize.py','supervise.sh','checkpoint-decision.json','first-three-audit.json',
   'finalize-after-supervisor.sh','full-atom/audit.py','full-atom/site-audit.json')
   if (work/name).is_file())
(work/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(work)}\n' for p in sorted(set(assets))))
print(json.dumps({k:v for k,v in summary.items() if k not in ('paired','checkpoint_decision')},indent=2))
