import csv
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

work=Path(__file__).resolve().parent
project=work.parents[1]
archive=work.parent/'two-track-calibration-20261125'
def read(f, default=None):
    return json.loads(f.read_text()) if f.is_file() else default
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
def seqsha(s):
    return hashlib.sha256(s.encode()).hexdigest()
def table(f, delimiter):
    with f.open(newline='') as stream:
        x=csv.DictReader(stream,delimiter=delimiter)
        return x.fieldnames,list(x)
def write(f, keys, rows, delimiter):
    with f.open('w',newline='') as stream:
        x=csv.DictWriter(stream,keys,delimiter=delimiter)
        x.writeheader();x.writerows(rows)

routes={'TL1A':['history/TL1A','TL1A/A','TL1A/B','TL1A/C'],'IL7RA':['IL7RA']}
baseline={'TL1A':'20261125_v07','IL7RA':'20261125_v08'}
plan=read(work/'preregister.json')
summary={}
sensitivity=read(work/'sensitivity/status.json')
assert sensitivity and sensitivity['stage']=='complete'
sensitivity_risk=sensitivity.get('required') and (
    not sensitivity['protein_pose']['passed'] or sensitivity['paper_candidate']['hard_overlaps']>0
)
def conditional_profile_risk(cid):
    return bool(sensitivity_risk and sensitivity.get('candidate')==cid)
for t,listed in routes.items():
    src=project/'submissions'/t/baseline[t]
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=src,check=True)
    cols,rows=table(src/'sequences.csv',',')
    mapcols,labels=table(src/'candidate_mapping.tsv','\t')
    retained={x['sequence'] for x in rows}
    additions=[]
    reports=[]
    added_novelty=[]
    for route in listed:
        p=work/route
        audits=read(p/'properties/summary.json',[])
        if not audits:continue
        novelty=archive/'novelty/preflights'/f'motif-epitope-{t.lower()}-{p.name}.json'
        ref_checks=read(novelty,{}).get('candidates',[])
        policy=read(p/'decisions.json')
        sequences=read(p/'inference/inputs/sequences.json')
        by_id={(a['id'],a['seed']):a for a in read(p/'model-records.json')}
        for audit in audits:
            if not audit['eligible_to_screen_novelty']:continue
            cid=audit['id']
            if sequences[cid] in retained:continue
            matches=[a for a in ref_checks if a.get('candidate',a.get('id',a.get('name')))==cid]
            match=next((a for a in matches if a.get('decision')=='no_conflict_with_available_local_refs'
                        and a['sequence_sha256']==seqsha(sequences[cid])),None)
            if match is None:continue
            added_novelty.append(match)
            holdouts=plan['holdout_seeds']
            assert {a['seed'] for a in audit['checks']}==set(holdouts)
            assert all(a.get('remaining_lanes') for a in policy['observations'] if a['seed'] in holdouts and a['candidate']==cid)
            additions.append(dict(name=cid,sequence=sequences[cid]))
            retained.add(sequences[cid])
            role='independent_backup' if 'independent' in audit['lanes'] else 'paired_confirmed_backup'
            if conditional_profile_risk(cid):
                role='conditional_property_backup'
            labels.append(dict(name=cid,role=role,source=str(p.relative_to(project))))
            scores={s:by_id[cid,s]['scores'] for s in holdouts}
            entry=dict(id=cid,role=role,profile=policy['profile'],lanes=audit['lanes'],holdout_scores=scores,
                       novelty_evidence=str(novelty.relative_to(project)),
                       raw_report=str((p/'properties/summary.json').relative_to(project)))
            if sensitivity.get('candidate')==cid:
                entry['profile_sensitivity']=dict(seed=sensitivity['seed'],
                    score_delta=sensitivity['paper_candidate_vs_parent'],
                    historic_score_delta=sensitivity['historic_candidate_vs_parent'],
                    pose_pass=sensitivity['protein_pose']['passed'],
                    binder_rmsd_A=sensitivity['protein_pose']['binder_rmsd_A'],
                    contact_jaccard=sensitivity['protein_pose']['jaccard'],
                    hard_overlaps=sensitivity['paper_candidate']['hard_overlaps'],
                    overlap_details=sensitivity['geometry_diagnostic']['paper_candidate']['hard_overlaps'],
                    official_profile_verified=False)
            reports.append(entry)
    dst=src
    if additions:
        version=int(src.name.rsplit('v',1)[1])+1
        dst=src.with_name(src.name.rsplit('v',1)[0]+f'v{version:02d}')
        assert len(rows)+len(additions)<=20
        if not dst.exists():
            stage=Path(tempfile.mkdtemp(prefix='.local-motif-draft-',dir=src.parent))
            shutil.copytree(src,stage,dirs_exist_ok=True)
            write(stage/'sequences.csv',cols,[*rows,*additions],',')
            write(stage/'candidate_mapping.tsv',mapcols,labels,'\t')
            ncols,previous_novelty=table(src/'NOVELTY_PREFLIGHT.tsv','\t')
            retain_ids={row['name'] for row in rows}
            new_novelty=[dict(row,draft=dst.name) for row in previous_novelty if row['candidate'] in retain_ids]
            for record in added_novelty:
                new_novelty.append(dict(track=t,draft=dst.name,candidate=record['candidate'],
                    length=record['length'],sequence_sha256=record['sequence_sha256'],decision=record['decision'],
                    team_exact=len(record['draft_or_batch_exact']),broad_exact=len(record['broad_exact']),
                    targeted_exact=len(record['targeted_exact']),known_70_80=len(record['known_70_80']),
                    other_70_80=len(record['other_70_80_review'])))
            assert {row['candidate'] for row in new_novelty}=={row['name'] for row in rows+additions}
            write(stage/'NOVELTY_PREFLIGHT.tsv',ncols,new_novelty,'\t')
            d=stage/'design_summary.md'
            text=d.read_text()+'\n\n### 双赛道补充复评\n'
            for a in reports:
                scores='/'.join(f"{row['best_pair_min']:.3f}" for row in a['holdout_scores'].values())
                text+=f"\n{a['id']} 由 fixed_2 A53N 得到。完整三聚体留出得 {scores}，姿态稳定，疏水暴露下降。"
                if check:=a.get('profile_sensitivity'):
                    delta=check['score_delta']['best_pair_min']
                    pose='姿态通过' if check['pose_pass'] else '姿态未过门槛'
                    text+=f"论文日程配对分差 {delta:+.3f}，{pose}"
                    if check['hard_overlaps']:
                        distance=min(item['distance_A'] for item in check['overlap_details'])
                        text+=f"，有 {distance:.2f} Å 的跨链碰撞"
                    text+='。'
                text+=('列为有条件的性质备选。' if conditional_profile_risk(a['id']) else '列为备选。')+'\n'
            d.write_text(text)
            (stage/'ROUND_NOMINATIONS.json').write_text(json.dumps(reports,indent=2)+'\n')
            (stage/'README.md').write_text(f'本地草稿 {dst.name}，共 {len(rows)+len(additions)} 条。\n')
            f=stage/'FINAL_PREFLIGHT.json'
            meta=read(f)
            meta.update(rows=len(rows)+len(additions),added=[x['name'] for x in additions],summary_chars=len(text),
                        previous_version=src.name,uploaded=False,submitted=False,official_novelty='unverified',
                        current_novelty_table='NOVELTY_PREFLIGHT.tsv',
                        pending_profile_geometry=[a['id'] for a in reports if conditional_profile_risk(a['id'])],
                        round_novelty_sources=[a['novelty_evidence'] for a in reports])
            f.write_text(json.dumps(meta,indent=2,ensure_ascii=False)+'\n')
            (stage/'SHA256SUMS').write_text(''.join(f'{sha(f)}  {f.name}\n'
                for f in sorted(stage.iterdir()) if f.is_file() and f.name!='SHA256SUMS'))
            subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=stage,check=True)
            stage.rename(dst)
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=dst,check=True)
    _,actual=table(dst/'sequences.csv',',')
    assert actual==rows+additions
    assert 0<len(actual)<=20
    assert len({a['name'] for a in actual})==len(actual)==len({a['sequence'] for a in actual})
    assert all(re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWY]{40,100}',a['sequence']) for a in actual)
    assert {a['name'] for a in actual}=={a['name'] for a in labels}
    summary[t]=dict(draft=str(dst.relative_to(project)),count=len(actual),added=[x['name'] for x in additions],
                    qualitative_evidence=reports,uploaded=False,submitted=False)
(work/'draft-changes.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps({t:dict(count=x['count'],added=x['added']) for t,x in summary.items()}))
