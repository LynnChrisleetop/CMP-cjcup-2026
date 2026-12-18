from pathlib import Path
import sys

work = Path(__file__).resolve().parent
old = work.parents[1] / 'two-track-surface-direction-20261126'
sys.path.insert(0, str(old))
import common as c

tail = 'tl_dualmotif69_2_variant1_tail72'
fixed = 'tl_prospective_fixed_2'
state = c.read(work/'state.json')
full = state['stage'] == 'complete'
observed = c.read(work/'geometry-observed.json')
config = c.read(work/'preregister.json')
rows = c.read(work/'model-records.json')
sequence = c.read(work/'inference/inputs/sequences.json')
reference_folder = Path(observed['coordinates']['original_75'])
profile = config['profile']

def from_folder(d, candidate, seed):
    return c.observation(d,'TL1A',candidate,seed,profile,sequence[candidate])

def rel(path):
    return str(path.relative_to(c.project))

def yes(values):
    return min(values['scores']['best_pair_min'],values['scores']['worst_pair_min'],values['scores']['merged_min'])

reference, ref_coord = from_folder(reference_folder,tail,75)
archive = []
for s in (72,73,74,75):
    tag=f'prior_{s}' if s!=75 else 'original_75'
    folder=Path(observed['coordinates'][tag])
    source, coord = from_folder(folder,tail,s)
    topo = c.design_pose(ref_coord,coord,'TL1A')
    closest = observed['raw'][tag]['physical_neighbor']
    archive.append(dict(seed=s,raw=source,pose_to_original_75=topo,nearest_raw_chain=closest,
                        nearest_mapped_chain=topo['chain_map']['ABC'.index(closest)]))
by_seed={(x['candidate_id'],x['seed']):x for x in rows}
out = []
proposals = []
published_artifacts=[]
for record in rows:
    seed, candidate = record['seed'],record['candidate_id']
    directory = c.evaluations/record['source']
    actual, coord = from_folder(directory,candidate,seed)
    assert record['model_sha256']==actual['model_sha256']
    assert record['raw_confidence_sha256']==actual['raw_confidence_sha256']
    pose = c.design_pose(ref_coord,coord,'TL1A') if candidate==tail else None
    contrast = by_seed.get((fixed,seed))
    if seed==75:
        contrast=reference
    summary = {**record,'evaluation_role':'same_seed_replay' if seed==75 else (
        'independent_holdout' if candidate==tail else 'matched_control'),
               'pose_to_archived_75':pose,'deltas_vs_matched_reference':
                c.score_deltas(record,contrast) if candidate==tail and contrast else None}
    if pose:
        nearby = observed['raw'][f'new_{seed}']['physical_neighbor']
        summary.update(nearest_raw_chain=nearby,nearest_mapped_chain=pose['chain_map']['ABC'.index(nearby)],
                       nearest_geometry=observed['raw'][f'new_{seed}']['chains'][nearby])
    summary_file = directory/'clash-pose-summary.json'
    c.dump(summary_file,summary)
    out.append(summary)
    sources = [directory/name for name in ('model.pdb','model.cif','confidence-native.npz','schedule-trace.json','result.json')]
    sources.extend([summary_file,work/'preregister.json'])
    published_artifacts.extend(sources)
    proposals.append(dict(evaluation_id=f'two-track-clash-pose-20261126:TL1A:{candidate}:{seed}',
                          candidate_id=candidate,evaluator_name='ESMFold2 history and strict ipSAE_min',
                          evaluator_version=config['runtime_commit'],evaluation_role=summary['evaluation_role'],
                          seed=seed,status='completed',summary_path=rel(summary_file),config_path=rel(work/'preregister.json'),
                          artifacts={rel(x):c.sha(x) for x in sources}))
clash_seeds = [x['seed'] for x in out if x['candidate_id']==tail and x['hard_overlaps']]
recurrence = [x['seed'] for x in out if x['candidate_id']==tail and x['seed'] in (78,79)
              and any(a[0][1:]==[30,'ARG','NH1'] and a[1][1:]==[117,'TYR','OH'] and a[1][0]==x['nearest_raw_chain']
                      for a in x['nearest_geometry']['hard_overlaps'])]
complete = dict(state=state,archived=archive,predictions=out,hard_overlap_seeds=clash_seeds,
                independent_same_site_recurrence=recurrence,rosetta=c.read(work/'rotamer-diagnostics/mechanism-summary.json'),
                profile=config['profile'],raw_structures_used_for_decision=True)
c.dump(work/'branch-summary.json',complete)
if full:
    assert len(out)==5 and config['matrix']=={'75':[tail],'78':[fixed,tail],'79':[fixed,tail]}
    c.dump(work/'central-evaluation-proposals.json',proposals)
    artifacts=published_artifacts + [work/name for name in ('branch-summary.json','central-evaluation-proposals.json',
               'model-records.json','geometry-audit.json','geometry-observed.json','gpu-events.jsonl','state.json',
               'geometry.py','rosetta-ablation.py','run.py','summarize.py','rotamer-diagnostics/mechanism-summary.json')]
    artifacts.extend(work.glob('rotamer-diagnostics/*/model.pdb'))
    (work/'SHA256SUMS').write_text(''.join(f'{c.sha(p)}  {p.relative_to(work)}\n' for p in sorted(set(artifacts))))
print(dict(full=full, archived=[(x['seed'],x['nearest_raw_chain'],x['nearest_mapped_chain'],x['pose_to_original_75']['binder_rmsd_A'],x['pose_to_original_75']['jaccard']) for x in archive],count=len(out),hard_overlap_seeds=clash_seeds,holdout_recurrence=recurrence))
