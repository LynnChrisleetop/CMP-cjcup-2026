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
branches={t:tuple(str(f.parent.relative_to(root)) for f in sorted((root/t).glob('**/ledger-proposals.json'))) for t in ('TL1A','IL7RA')}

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
    dst=src.with_name('20261126_'+f"v{int(src.name.rsplit('v',1)[1])+1:02d}")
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
    refreshed=root/'evidence'/f'v10-{track}-novelty.json'
    for entry in read(refreshed)['candidates']:
        audit[entry['candidate']]=novelty_row(track,dst.name,entry)
        if entry['decision']!='no_conflict_with_available_local_refs':
            roster[entry['candidate']].update(draft_included=False,reason=entry['decision'])
    selected=[x for x in baseline if roster[x['name']]['draft_included']]
    updated=[]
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
            if track=='IL7RA' and cid not in read(route/'alternate-qualified-filtered.json',[]):
                continue
            novelty_path=route/'round-novelty.json'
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
        shutil.copyfile(refreshed,stage/'ROUND_BASELINE_NOVELTY.json')
        method=stage/'design_summary.md'
        text=method.read_text()+'\n\n### 新一轮同协议复核\n\n'
        text+="本轮补充公开参考、新颖性和形状证据，逐项去留见本轮共享报告。\n"
        if fresh:
            text+='完成留出、性质及本地新颖性复核后新增 '+ '、'.join(x['name'] for x in fresh)+'。\n'
        if any('tail72' in x['name'] for x in fresh):
            text+="末端缩短代表通过两次独立复评，列为独立骨架备选。疏水斑块对计算口径敏感，保留可开发性提示。\n"
        if track=='TL1A':
            text+="末端缩短代表保留独立备选角色。种子75的原序列与两个表面改型均复现 Arg30 与邻亚基 Tyr117 的计算硬碰撞，记录为单种子几何风险。\n"
            risk=root/'TL1A/property-pair/seed75-overlap-audit.json'
            if risk.is_file(): shutil.copyfile(risk,stage/'TAIL72_GEOMETRY_RISK.json')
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
