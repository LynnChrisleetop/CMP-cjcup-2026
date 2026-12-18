from pathlib import Path
import json

work = Path(__file__).resolve().parent
source = work/'full-atom/audit.py'
scope = {'__file__': str(source)}
exec(compile(source.read_text().split('\ndata = {',1)[0],str(source),'exec'),scope)
scope['here'] = work/'live-full-atom'
scope['here'].mkdir(exist_ok=True)
rows = json.loads((work/'model-records.json').read_text())
gate = json.loads((work/'gate-policy.json').read_text())['robust_severe_focal']
past = work/'live-site-audit.json'
results = json.loads(past.read_text()) if past.is_file() else {}
for row in rows:
    if 'aligned_pose' not in row:
        continue
    seed = row['seed']
    profile = row['profile']
    label = f'{profile}_seed{seed}'
    if label in results:
        continue
    audit = scope['audit'](label,work.parents[1]/row['source']/'model.pdb')
    pose = row['aligned_pose']
    site = audit['chains']['ABC'[pose['chain_map'].index('B')]]
    dots = [v for v in site['site_probe_dots'] if v['type']==gate['probe_type']
            and v['source'] in ('NH1','NH2') and v['target']=='OH'
            and v['minimum_gap_A']<=gate['probe_minimum_gap_A_at_most']]
    risk = pose['target_rmsd_A']<=gate['target_core_rmsd_A_max'] and (
        site['min_N_to_O_A']<gate['direct_N_O_A_strictly_below'] or bool(dots))
    results[label] = dict(seed=seed,profile=profile,risk=risk,raw_distance_A=site['min_N_to_O_A'],
                          severe_probe_dots=dots,hard_overlaps=row['hard_overlaps'],pose=pose)
temp = past.with_suffix('.pending')
temp.write_text(json.dumps(results,indent=2)+'\n')
temp.replace(past)
for label,row in results.items():
    print(label,row['raw_distance_A'],row['risk'],row['hard_overlaps'])
