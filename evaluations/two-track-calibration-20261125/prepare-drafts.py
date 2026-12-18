from pathlib import Path
import csv, hashlib, json, re, shutil, subprocess, tempfile

work=Path(__file__).resolve().parent
project=work.parents[1]
audit=work/'novelty/novelty-summary.tsv'
def table(path, delimiter):
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter=delimiter)
        return reader.fieldnames,list(reader)
def write(path, columns, rows, delimiter):
    with path.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,columns,delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

_,preflight=table(audit,'\t')
assert len(preflight)==12
results={}
for t,count in [('TL1A',5),('IL7RA',7)]:
    base=project/'submissions'/t
    original=base/'20261125_v06'
    draft=base/'20261125_v07'
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=original,check=True)
    columns,old=table(original/'sequences.csv',',')
    assert columns==['name','sequence'] and len(old)==count
    findings=[r for r in preflight if r['track']==t]
    assert {r['candidate'] for r in findings}=={r['name'] for r in old}
    audited={r['candidate']:r for r in findings}
    assert all(hashlib.sha256(r['sequence'].encode()).hexdigest()==audited[r['name']]['sequence_sha256'] for r in old)
    conflict=[r['candidate'] for r in findings if r['decision']!='no_conflict_with_available_local_refs']
    assert conflict==(['alt80_L78N'] if t=='TL1A' else [])
    rows=[r for r in old if r['name'] not in conflict]
    assert 0<len(rows)<=20 and len({r['name'] for r in rows})==len(rows)==len({r['sequence'] for r in rows})
    assert all(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',r['sequence']) for r in rows)
    if not draft.exists():
        tmp=Path(tempfile.mkdtemp(prefix='.draft-preflight-',dir=base))
        shutil.copytree(original,tmp,dirs_exist_ok=True)
        write(tmp/'sequences.csv',columns,rows,',')
        mlabels,mapping=table(original/'candidate_mapping.tsv','\t')
        write(tmp/'candidate_mapping.tsv',mlabels,[r for r in mapping if r['name'] not in conflict],'\t')
        scols,score=table(audit,'\t')
        write(tmp/'NOVELTY_PREFLIGHT.tsv',scols,findings,'\t')
        summary=tmp/'design_summary.md'
        note='对同靶点的公开参照做本地比对，核对覆盖和序列一致性。结果受本地参考库范围限制，官方检查待确认。'
        if conflict:
            note+=' alt80_L78N 与较早候选存在 77/80 aa 完全一致片段，列作内部备选。'
        summary.write_text(summary.read_text()+'\n\n### 本地新颖性预检\n\n'+note+'\n')
        (tmp/'README.md').write_text(f'本地草稿 v07，共 {len(rows)} 条。评分与本地新颖性预检资料保存在共享项目。\n')
        meta=tmp/'FINAL_PREFLIGHT.json'
        v=json.loads(meta.read_text())
        v.update(rows=len(rows),added=[],summary_chars=len(summary.read_text()),local_format_pass=True,
            removed_to_internal_reserve=conflict,previous_version=original.name,official_novelty='unverified',
            server_validation='not run',uploaded=False,submitted=False,
            local_novelty='no_conflict_for_retained_rows_in_available_local_refs',
            local_novelty_audit=str(audit.relative_to(project)),audit_sha256=sha(audit))
        meta.write_text(json.dumps(v,indent=2,ensure_ascii=False)+'\n')
        (tmp/'SHA256SUMS').write_text(''.join(f'{sha(f)}  {f.name}\n'
             for f in sorted(tmp.iterdir()) if f.name!='SHA256SUMS' and f.is_file()))
        subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=tmp,check=True)
        tmp.rename(draft)
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=draft,check=True)
    assert table(draft/'sequences.csv',',')[1]==rows
    results[t]=dict(draft=str(draft.relative_to(project)),candidate_count=len(rows),
                    held_in_reserve=conflict,uploaded=False,submitted=False)
(work/'draft-status.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results))
