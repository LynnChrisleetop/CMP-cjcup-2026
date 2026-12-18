import csv,hashlib,json,re,shutil,subprocess,tempfile
from pathlib import Path

root=Path(__file__).resolve().parent
project=root.parents[1]
arm=root/'IL7RA-surface'
track=project/'submissions/IL7RA'
src=track/'20261125_v07'
dst=track/'20261125_v08'
candidate='il7_independent_surface_f847376e8d'
novelty=root/'novelty/preflights/il7-surface-property-seed63.json'
def j(path): return json.loads(path.read_text())
def sha_bytes(b): return hashlib.sha256(b).hexdigest()
def sha(path): return sha_bytes(path.read_bytes())
def read(path,delimiter):
    with path.open(newline='') as f:
        r=csv.DictReader(f,delimiter=delimiter)
        return r.fieldnames,list(r)
def write(path,columns,rows,delimiter):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,columns,delimiter=delimiter)
        w.writeheader();w.writerows(rows)

decision=j(arm/'final-decision.json')
allowed=decision['independent_property_or_score_confirmation'].get(candidate,[])
if 'property' not in allowed:
    print(json.dumps(dict(advanced=False,reason='required both predeclared property holdouts to pass')))
    raise SystemExit(0)
assert decision['stage']=='complete' and all(s in decision['run_seeds'] for s in (61,62,63))
assert 'no_conflict_with_available_local_refs' in novelty.read_text()
subprocess.run(['sha256sum','-c','--quiet','gpu-SHA256SUMS'],cwd=arm,check=True)
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=src,check=True)
proposal=next(row for row in j(arm/'selected.json') if row['id']==candidate)
sequence=proposal['sequence']
key=sha_bytes(sequence.encode())
assert key==proposal['sequence_sha256'] and key in novelty.read_text()
metrics={}
for s in (61,62,63):
    d=j(arm/f'reviews/seed{s}'/candidate/'decision.json')
    assert 'property' in d['eligible_lanes'] and d['glycan_geometry']['target_and_binder_compatible']>0
    metrics[s]=dict(ipsae=d['ipsae_min'],d_parent=d['paired_delta_vs_parent'],d_lead=d['paired_delta_vs_lead'],
         hydrophobic=d['observed_hydrophobic_SASA_delta_pp'],patch=d['observed_largest_patch_delta_A2'],
         glycan_compatible=d['glycan_geometry']['target_and_binder_compatible'])
cols,rows=read(src/'sequences.csv',',')
assert len(rows)<20 and candidate not in {r['name'] for r in rows} and sequence not in {r['sequence'] for r in rows}
assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',sequence)
if not dst.exists():
    tmp=Path(tempfile.mkdtemp(prefix='.draft-property-',dir=track))
    shutil.copytree(src,tmp,dirs_exist_ok=True)
    rows.append(dict(name=candidate,sequence=sequence))
    write(tmp/'sequences.csv',cols,rows,',')
    cols,maps=read(src/'candidate_mapping.tsv','\t')
    maps.append(dict(name=candidate,role='independent_family_property_backup',source=str(arm.relative_to(project))))
    write(tmp/'candidate_mapping.tsv',cols,maps,'\t')
    summary=tmp/'design_summary.md'
    levels='、'.join(f"{s} 为 {metrics[s]['ipsae']:.3f}" for s in (61,62,63))
    deltas='、'.join(f"{metrics[s]['hydrophobic']:+.2f}" for s in (62,63))
    patches='、'.join(f"{metrics[s]['patch']:+.2f}" for s in (62,63))
    summary.write_text(summary.read_text()+f'''
### 独立骨架的表面改良

{candidate} 与现有独立骨架备选属于同一结构家族。使用 SolubleMPNN 在重复结构中确认远离靶点的暴露区做有限改动，固定界面和折叠核心。ESMFold2 本地论文日程下的 ipSAE_min 在种子 {levels}。两次留出预测的疏水暴露相对未改亲本变化 {deltas} 个百分点，最大疏水斑块变化 {patches} Å²，均保留原姿态并找到 N182 相容构象。列为可开发性备选，官方预检待确认。
''')
    shutil.copy2(novelty,tmp/'NEW_CANDIDATE_NOVELTY.json')
    meta=j(src/'FINAL_PREFLIGHT.json')
    meta.update(rows=len(rows),added=[candidate],summary_chars=len(summary.read_text()),previous_version=src.name,
                local_format_pass=True,uploaded=False,submitted=False,official_novelty='unverified')
    (tmp/'FINAL_PREFLIGHT.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False)+'\n')
    (tmp/'README.md').write_text(f'本地草稿 v08，共 {len(rows)} 条。保留 v07 供复核。\n')
    (tmp/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n'
         for p in sorted(tmp.iterdir()) if p.is_file() and p.name!='SHA256SUMS'))
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=tmp,check=True)
    tmp.rename(dst)
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=dst,check=True)
_,verified=read(dst/'sequences.csv',',')
assert any(row['name']==candidate and row['sequence']==sequence for row in verified)
record=dict(advanced=True,candidate=candidate,draft=str(dst.relative_to(project)),
            rows=len(verified),promote_main=False,metrics=metrics,uploaded=False,submitted=False)
(root/'il7-surface-draft-advancement.json').write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps(record))
