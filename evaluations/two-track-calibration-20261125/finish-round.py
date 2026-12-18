import csv,hashlib,json,subprocess
from datetime import datetime
from pathlib import Path

work=Path(__file__).resolve().parent
project=work.parents[1]
def read(path, default=None):
    f=work/path
    return json.loads(f.read_text()) if f.is_file() else default
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
assert (work/'QUEUE_EXITED').is_file() and (work/'tl1a-two-subunit/COMPLETE').is_file(), 'GPU queue not fully verified'
for arm,checksums in [('bridge','SHA256SUMS'),('diagnostics','SHA256SUMS'),
                     ('novelty','SHA256SUMS'),('IL7RA-surface','gpu-SHA256SUMS'),
                     ('TL1A-interface','result-SHA256SUMS')]:
    subprocess.run(['sha256sum','-c','--quiet',checksums],cwd=work/arm,check=True)
summary=dict(completed=True,device='already authorized OpenFold3 A100-SXM4-80GB',
    seed59_bridge=read('bridge/decisions-seed59.json'),
    seed56_tl1a_bridge=read('bridge/decisions-seed56.json'),
    selected_profiles=read('bridge/profile-decisions.json'),
    outcomes=[],drafts={},uploaded=False,submitted=False)
for route in ('IL7RA-surface','TL1A-interface'):
    d=read(f'{route}/final-decision.json')
    assert d['stage']=='complete'
    summary['outcomes'].append(dict(initial_route=route,**{k:v for k,v in d.items() if k not in ('full_records','review_paths')}))
for route in ('independent/TL1A','independent/IL7RA','tl1a-two-subunit/TL1A'):
    count=read(f'{route}/stage-counts.json')
    generation=read(f'{route}/generation-state.json')
    validate=read(f'{route}/validation-state.json')
    assert count is not None and validate['stage']=='complete' and generation['stage']=='complete'
    outcome=read(f'{route}/complex-observations.json',[])
    summary['outcomes'].append(dict(initial_route=route,counts=count,generation=generation,
        all_models=[{k:r[k] for k in ('candidate','seed','best_pair_min','worst_pair_min','merged_min','source')}
                    for r in outcome],properties=read(f'{route}/properties/summary.json',[])))
for track in ('TL1A','IL7RA'):
    d=sorted((project/'submissions'/track).glob('20*_v*'))[-1]
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=d,check=True)
    with (d/'sequences.csv').open(newline='') as stream:
        rows=list(csv.DictReader(stream))
    v=json.loads((d/'FINAL_PREFLIGHT.json').read_text())
    assert len(rows)==v['rows'] and len(rows)==len({r['sequence'] for r in rows})==len({r['name'] for r in rows})
    assert v['local_format_pass'] and not v['uploaded'] and not v['submitted']
    summary['drafts'][track]=dict(path=str(d.relative_to(project)),count=len(rows),preflight=v)
summary['selector_features']=read('selector/coverage.json')
efficiency=[]
for route,time_key,confirmation in [('IL7RA-surface','started_as_gpu_inference','independent_property_or_score_confirmation'),
                                  ('TL1A-interface','gpu','both_holdouts_support')]:
    events=[json.loads(line) for line in (work/route/'timings.jsonl').read_text().splitlines()]
    gpu_wall=sum(x['seconds'] for x in events if x.get(time_key))
    passed=len(read(f'{route}/final-decision.json')[confirmation])
    efficiency.append(dict(route=route,measured_gpu_process_wall_s=round(gpu_wall,2),
       stable_pass=passed,stable_pass_per_GPU_process_hour=3600*passed/gpu_wall if gpu_wall else None))
for route in ('independent/TL1A','independent/IL7RA','tl1a-two-subunit/TL1A'):
    d=work/route
    count=read(f'{route}/stage-counts.json')
    generation=read(f'{route}/generation-state.json')['generation_seconds']
    started=(d/'validation-protocol.json').stat().st_mtime
    ended=(d/'stage-counts.json').stat().st_mtime
    occupancy=generation+max(0,ended-started)
    property_verified=read(f'{route}/properties/summary.json',[])
    passed=sum(r.get('all_glycans_compatible',False) for r in property_verified)
    efficiency.append(dict(route=route,reserved_slot_wall_s_including_CPU=round(occupancy,2),
       geometry_families_passing_fold=count['novel_families_that_pass_fold'],stable_new_families=passed,
       stable_new_families_per_slot_hour=3600*passed/occupancy if occupancy else None))
summary['efficiency']=efficiency
paths=[]
for route in ('independent/TL1A','independent/IL7RA','tl1a-two-subunit/TL1A'):
    src=work/route
    paths.extend(p for p in src.glob('*.json') if p.is_file())
    for pattern in ('seed6[123]/*/result.json','seed6[123]/*/confidence-native.npz','seed6[123]/*/model.pdb',
                    'seed6[123]/*/schedule-trace.json','outputs/intermediate_designs_inverse_folded/*.cif'):
        paths.extend(src.glob(pattern))
summary['checksums']={'independent_paths':len(paths),'output':'independent-SHA256SUMS'}
(work/'independent-SHA256SUMS').write_text(''.join(f'{digest(f)}  {str(f.relative_to(work))}\n' for f in sorted(set(paths))))
subprocess.run(['sha256sum','-c','--quiet','independent-SHA256SUMS'],cwd=work,check=True)
(work/'round-summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(dict(drafts={a:b['count'] for a,b in summary['drafts'].items()},
    counts=[r.get('counts') for r in summary['outcomes'] if 'counts' in r],
    selector=summary['selector_features'],completed=True,uploaded=False,submitted=False)))
