from collections import Counter
from pathlib import Path
import json
import subprocess
import sys

work = Path(__file__).resolve().parent
prior = work.parents[1] / 'two-track-clash-pose-20261126/TL1A'
sys.path.insert(0,str(prior))
from geometry import observed

def read(name):
    return json.loads((work/name).read_text())

status = read('state.json')
policy = read('gate-policy.json')
report = dict(stage='blocked',continue_on_gpu=False,checkpoint_status=status)
if status['stage']=='checkpoint':
    subprocess.run([sys.executable, '-Bu', str(work/'full-atom/audit.py')], check=True)
    chemical = read('full-atom/site-audit.json')['models']
    matrix = read('preregister.json')
    ids = set(matrix['ids'])
    seeds = policy['checkpoint_history_seeds']
    rows = read('model-records.json')
    records = {(r['candidate_id'],r['seed']) for r in rows if r['profile']=='history'}
    if {(i,s) for i in ids for s in seeds} <= records:
        tail_rows = [r for r in rows if r['seed'] in seeds and r['profile']=='history' and 'aligned_pose' in r]
        marks = Counter()
        chemical_focal_seeds = []
        focal = policy['robust_severe_focal']
        geometry = {}
        for row in tail_rows:
            path = work.parents[1] / row['source']
            raw = observed(path)
            mapping = dict(zip('ABC',row['aligned_pose']['chain_map']))
            overlap = {(tuple(binder),(mapping[chain],*target)) for letter in 'ABC'
                       for binder,(chain,*target) in raw['chains'][letter]['hard_overlaps']}
            reliable_chain_mapping = row['aligned_pose']['target_rmsd_A']<=focal['target_core_rmsd_A_max']
            focal_chain = next(k for k,val in mapping.items() if val=='B')
            site = chemical[f"history_seed{row['seed']}"]['chains'][focal_chain]
            severe_dots = [d for d in site['site_probe_dots'] if d['type']==focal['probe_type'] and d['source'] in ('NH1','NH2') and d['target']=='OH' and d['minimum_gap_A']<=focal['probe_minimum_gap_A_at_most']]
            focal_severe = site['min_N_to_O_A']<focal['direct_N_O_A_strictly_below'] or bool(severe_dots)
            if reliable_chain_mapping:
                marks.update(overlap)
                if focal_severe:
                    chemical_focal_seeds.append(row['seed'])
            geometry[row['seed']] = dict(overlaps=sorted(overlap), reliable_chain_mapping=reliable_chain_mapping,
                focal_raw_chain=focal_chain, focal_N_O_min_A=site['min_N_to_O_A'], focal_severe_probe_dots=severe_dots,
                focal_robust_severe=focal_severe, nearest_min_A=min(v['arg30_NH1_to_Tyr117_OH_A'] for v in raw['chains'].values()))
        repeated = [dict(atom_pair=pair,count=n) for pair,n in marks.items() if n>=2]
        stop = bool(repeated) or len(chemical_focal_seeds)>=2
        report.update(stage='repeat_geometry_stop' if stop else 'resume_authorized',
                      continue_on_gpu=not stop,conditional_backup=bool(chemical_focal_seeds) or any(item['overlaps'] for item in geometry.values()),
                      robust_focal_severe_seeds=chemical_focal_seeds,
                      repeated_hard_atom_pairs=repeated,geometry_by_seed=geometry)
pending = work/'checkpoint-decision.pending'
pending.write_text(json.dumps(report,indent=2)+'\n')
pending.replace(work/'checkpoint-decision.json')
print(json.dumps(report),flush=True)
sys.exit(0 if report['continue_on_gpu'] else 1)
