import csv
import difflib
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

root=Path(__file__).resolve().parent
project=root.parents[1]
prior=root.parent/'two-track-calibration-20261125'
policy=json.loads((root/'draft-policy.json').read_text())
plan=json.loads((root/'preregister.json').read_text())
cross=json.loads((root/'crossover/decision.json').read_text())
branches={'TL1A':('TL1A/rfd3','TL1A/bindcraft'),'IL7RA':('IL7RA/c25','IL7RA/alternate','IL7RA/alternate-boltz')}

def read(path,default=None):
    return json.loads(path.read_text()) if path.is_file() else default

def table(path,delimiter):
    with path.open(newline='') as stream:
        reader=csv.DictReader(stream,delimiter=delimiter)
        return reader.fieldnames,list(reader)

def write_table(path,fields,rows,delimiter):
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fields,delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)

def sha_bytes(data):
    return hashlib.sha256(data).hexdigest()

def checksums(path):
    subprocess.run(['sha256sum','--check','--quiet','SHA256SUMS'],cwd=path,check=True)

def local_novelty(source,cid,sequence):
    row=next((x for x in read(source,{}).get('candidates',[]) if x.get('candidate')==cid),None)
    if row and row['decision']=='no_conflict_with_available_local_refs' and row['sequence_sha256']==sha_bytes(sequence.encode()):
        return row
    return None

def novelty_row(track,version,row):
    return dict(track=track,draft=version,candidate=row['candidate'],length=row['length'],sequence_sha256=row['sequence_sha256'],
        decision=row['decision'],team_exact=len(row.get('draft_or_batch_exact',[])),broad_exact=len(row.get('broad_exact',[])),
        targeted_exact=len(row.get('targeted_exact',[])),known_70_80=len(row.get('known_70_80',[])),
        other_70_80=len(row.get('other_70_80_review',[])))

summary={}
for track,routes in branches.items():
    src=project/'submissions'/track/policy['baseline']
    dst=src.with_name(src.name.rsplit('v',1)[0]+f"v{int(src.name.rsplit('v',1)[1])+1:02d}")
    checksums(src)
    cols,baseline=table(src/'sequences.csv',',')
    mcols,mapping=table(src/'candidate_mapping.tsv','\t')
    ncols,nrows=table(src/'NOVELTY_PREFLIGHT.tsv','\t')
    audit={x['candidate']:dict(x,draft=dst.name) for x in nrows}
    roster={x['name']:dict(x,draft_included=True,reason='retained supported evidence') for x in mapping}
    if track=='IL7RA':
        for cid,status in policy['IL7RA_archive_exclusions'].items():
            roster[cid].update(role=status,draft_included=False,reason='archive family and confidence review')
        overlay=read(src/'NEW_CANDIDATE_NOVELTY.json',{})
        for entry in overlay.get('candidates',[]):
            audit[entry['candidate']]=novelty_row(track,dst.name,entry)
    selected=[x for x in baseline if roster[x['name']]['draft_included']]
    updated=[]
    if track=='TL1A':
        report=cross['a53n']
        cid=report['id']
        role=report['role']
        if role=='qualified_for_property_preflight':
            route=root/'crossover/paper_schedule'
            check=next((a for a in read(route/'properties/summary.json',[]) if a['id']==cid),{})
            seqs=read(route/'inference/inputs/sequences.json')
            known=prior/'novelty/preflights/protocol-scaffold-tl1a-paper_schedule.json'
            role='developability_backup' if check.get('eligible_to_screen_novelty') and local_novelty(known,cid,seqs[cid]) else 'conditional_property_backup'
        if role=='developability_backup' and not report['both_history_property_scores_within_tolerance']:
            role='conditional_protocol_backup'
        if role=='developability_backup' and cross['new_priority']==cid:
            role='priority_candidate'
            roster[plan['crossover_candidate_ids'][0]].update(role='historical_primary_control',
                reason='retained previous priority exact comparison control')
        roster[cid].update(role=role,reason='cross-schedule clash and property evidence')
        for event in cross['profile_pairs']:
            if event['candidate']=='tl1a_surface_followup_1' and event['rank_reversal']:
                roster[event['candidate']]['reason']='retained archive evidence with observed schedule rank reversal'
        if role=='internal_reserve':
            roster[cid]['draft_included']=False
            selected=[row for row in selected if row['name']!=cid]
        updated.append(dict(id=cid,role=role,evidence='crossover/decision.json'))

    known_sequences={row['sequence'] for row in selected}
    fresh=[]
    for rel in routes:
        route=root/rel
        prop=read(route/'properties/summary.json',[])
        if not prop:
            continue
        seqs=read(route/'inference/inputs/sequences.json')
        records={(r['id'],r['seed']):r for r in read(route/'model-records.json')}
        for check in prop:
            cid=check['id']
            if not check['eligible_to_screen_novelty'] or seqs[cid] in known_sequences or cid in roster:
                continue
            if route.name.startswith('alternate') and cid not in read(route/'alternate-qualified-filtered.json',[]):
                continue
            novelty_path=prior/'novelty/preflights'/f'protocol-scaffold-{track.lower()}-{route.name}.json'
            novelty=local_novelty(novelty_path,cid,seqs[cid])
            if novelty is None:
                continue
            holds=plan['holdout_seeds']
            if route.name=='c25' and any(
                records[cid,seed]['scores']['best_pair_min']<max(.55,records['il7_long_design_7_1',seed]['scores']['best_pair_min']-.05)
                for seed in holds):
                continue
            assert {x['seed'] for x in check['checks']}==set(holds)
            role='independent_backup' if 'independent' in check['lanes'] or route.name=='c25' else 'developability_backup'
            fresh.append(dict(name=cid,sequence=seqs[cid]))
            known_sequences.add(seqs[cid])
            audit[cid]=novelty_row(track,dst.name,novelty)
            roster[cid]=dict(name=cid,role=role,source=str(route.relative_to(project)),draft_included=True,
                             reason='held-out pose and score plus local property and novelty evidence')
            updated.append(dict(id=cid,role=role,evidence=str((route/'properties/summary.json').relative_to(root))))
    selected+=fresh
    assert 0<len(selected)<=policy['max_per_track']
    assert len({x['sequence'] for x in selected})==len({x['name'] for x in selected})==len(selected)
    assert all(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',x['sequence']) for x in selected)
    for i,entry in enumerate(selected):
        assert entry['name'] in audit
        assert audit[entry['name']]['sequence_sha256']==sha_bytes(entry['sequence'].encode())
        for other in selected[:i]:
            assert difflib.SequenceMatcher(None,other['sequence'],entry['sequence'],autojunk=False).find_longest_match().size<=.9*len(other['sequence'])
    included=[{k:roster[x['name']][k] for k in mcols} for x in selected]
    if not dst.exists():
        stage=Path(tempfile.mkdtemp(prefix='.local-protocol-scaffold-',dir=src.parent))
        shutil.copytree(src,stage,dirs_exist_ok=True)
        write_table(stage/'sequences.csv',cols,selected,',')
        write_table(stage/'candidate_mapping.tsv',mcols,included,'\t')
        write_table(stage/'NOVELTY_PREFLIGHT.tsv',ncols,[audit[row['name']] for row in selected],'\t')
        ordered=list(roster.values())
        write_table(stage/'ROUND_ROSTER.tsv',list(ordered[0]),ordered,'\t')
        method=stage/'design_summary.md'
        text=method.read_text()+'\n\n### 新一轮同协议复核\n\n'
        if track=='TL1A':
            a=cross['a53n']
            label={'priority_candidate':'本地优先候选','developability_backup':'性质备选','conditional_property_backup':'条件性质备选',
                   'conditional_protocol_backup':'推理日程敏感的性质备选','internal_reserve':'内部备选'}[roster[a['id']]['role']]
            pairs=[x for x in cross['profile_pairs'] if x['candidate']==a['id']]
            d=lambda k:'/'.join(f"{x['profile_delta'][k]['best_pair_min']:+.3f}" for x in pairs)
            text+=f"完整三聚体配对复评中，A53N 在论文日程分差为 {d('paper_schedule')}，历史日程为 {d('history')}。"
            text+=f"原碰撞复现状态和性质证据见复核报告，评定为{label}。\n"
        else:
            text+="保留经独立留出复核的主力和性质备选，低证据及历史失败代表移入本地复评登记。\n"
        if fresh:
            text+='完成留出、性质及本地新颖性复核后新增 '+ '、'.join(x['name'] for x in fresh)+'。\n'
        method.write_text(text)
        (stage/'ROUND_NOMINATIONS.json').write_text(json.dumps(updated,ensure_ascii=False,indent=2)+'\n')
        excluded=[x for x in roster.values() if not x['draft_included']]
        meta=read(stage/'FINAL_PREFLIGHT.json')
        meta.update(rows=len(selected),summary_chars=len(text),added=[x['name'] for x in fresh],
                    previous_version=src.name,official_novelty='unverified',official_validation='not run',
                    local_format_pass=True,excluded_this_round=[x['name'] for x in excluded],
                    conditional_draft_rows=[x['name'] for x in roster.values() if x['draft_included'] and x['role'].startswith('conditional')],
                    uploaded=False,submitted=False)
        (stage/'FINAL_PREFLIGHT.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n')
        (stage/'README.md').write_text(f'本地草稿 {dst.name} 共 {len(selected)} 条。ROUND_ROSTER 中记录历史对照、条件项和去留。\n')
        (stage/'SHA256SUMS').write_text(''.join(f'{sha_bytes(f.read_bytes())}  {f.name}\n'
            for f in sorted(stage.iterdir()) if f.is_file() and f.name!='SHA256SUMS'))
        checksums(stage)
        stage.rename(dst)
    checksums(dst)
    assert table(dst/'sequences.csv',',')[1]==selected
    summary[track]=dict(draft=str(dst.relative_to(project)),count=len(selected),
                        added=[x['name'] for x in fresh],excluded=[x['name'] for x in roster.values() if not x['draft_included']],
                        roles_updated=updated,uploaded=False,submitted=False)
(root/'draft-changes.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(summary,ensure_ascii=False))
