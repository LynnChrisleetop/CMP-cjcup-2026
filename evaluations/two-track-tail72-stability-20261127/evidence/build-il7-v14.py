import csv,hashlib,json,re,shutil,subprocess,tempfile
from pathlib import Path
e=Path(__file__).resolve().parent
b=e.parent/'IL7RA/partial-backbone'
source=Path('submissions/IL7RA/20261126_v13')
target=source.with_name('20261127_v14')
cid='il7ra_stable_archive1_partial5_0_1'
base='il7_long_design_7_1'
read=lambda p:json.loads(p.read_text())
def write(path,data):path.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
pick=lambda rows,key,value:next(row for row in rows if row[key]==value)
props=pick(read(b/'properties/summary.json'),'id',cid)
assert props['graft_exit_code']==0 and props['eligible_to_screen_novelty'] and not props['new_binder_sequons']
assert {p['seed'] for p in props['checks']}=={130,131}
assert all(p['glycan_compatible'] and not p['other_close_glycosites'] and p['glycan_summary']['binder_overlap']==0 for p in props['checks'])
assert pick(read(b/'decisions.json')['qualified'],'id',cid)['lanes']==['independent_archive']
nov=pick(read(e/'partial5-augmented-novelty.json')['candidates'],'candidate',cid)
assert nov['decision']=='no_conflict_with_available_local_refs'
p=pick(read(b/'candidate-proposals.json'),'candidate_id',cid)
assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',p['sequence']) and p['sequence_sha256']==nov['sequence_sha256']==hashlib.sha256(p['sequence'].encode()).hexdigest()
models={(r['id'],r['seed']):r for r in read(b/'model-records.json')}
config=read(b/'blind-config.json')
assert config['absolute_ipSAE_min']==.55
scores={}
for seed in (129,130,131):
 m=models[cid,seed];c=models[base,seed]
 assert m['hard_overlaps']==0 and m['scores']['best_pair_min']>=.55
 scores[str(seed)]=dict(candidate=m['scores']['best_pair_min'],primary=c['scores']['best_pair_min'],relative=m['scores']['best_pair_min']-c['scores']['best_pair_min'])
assert not target.exists()
stage=Path(tempfile.mkdtemp(prefix='il7-v14-',dir=e))
shutil.copytree(source,stage,dirs_exist_ok=True)
role='independent_archive_backup'
route=str(b.relative_to(Path.cwd()))
note='Independent archive route met preregistered absolute 0.55 and both holdouts. Relative to 7_1, both holdouts miss −0.05; retain as independent backup.'
def add(name,row,delimiter='\t',transform=None):
 p=stage/name
 with p.open(newline='') as f:
  r=csv.DictReader(f,delimiter=delimiter); fields=r.fieldnames; rows=list(r)
 assert not any(cid in x.values() for x in rows)
 if transform: rows=[transform(x) for x in rows]
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fields,delimiter=delimiter);w.writeheader();w.writerows(rows+[row])
add('sequences.csv',dict(name=cid,sequence=p['sequence']),',')
add('candidate_mapping.tsv',dict(name=cid,role=role,source=route))
add('ROUND_ROSTER.tsv',dict(name=cid,role=role,source=route,draft_included='True',reason=note))
add('NOVELTY_PREFLIGHT.tsv',dict(track='IL7RA',draft=target.name,candidate=cid,length=nov['length'],sequence_sha256=nov['sequence_sha256'],decision=nov['decision'],team_exact=0,broad_exact=0,targeted_exact=0,known_70_80=0,other_70_80=0), transform=lambda r:dict(r,draft=target.name))
final=dict(candidate=cid,role=role,sequence_sha256=nov['sequence_sha256'],scores=scores,
   property=dict(instability_index=props['calculated_instability'],note='Computed descriptor; no experimental stability measured.'),
   sources={str(p.relative_to(Path.cwd())):sha(p) for p in (b/'blind-config.json',b/'model-records.json',b/'properties/summary.json',b/'conclusion.md',e/'partial5-augmented-novelty.json')},
   decision=note,official_novelty='unverified',uploaded=False,submitted=False)
write(stage/'ROUND_DIAGNOSTICS.json',final)
write(stage/'ROUND_NOMINATIONS.json',[dict(candidate=cid,role=role,reason=note)])
write(stage/'NEW_CANDIDATE_NOVELTY.json',nov)
s=stage/'design_summary.md'
s.write_text(s.read_text()+f'\n\n## 独立骨架补充依据\n\n{cid} 经两个留出种子复评，达到预登记的绝对 ipSAE_min 0.55 门槛。首筛 / 留出为 0.65962 / 0.64086 / 0.64847。两枚留出均低于 7_1 超过 0.05，仍为独立备选。建模糖链与硬碰撞检查通过。本地公开参考比对未见冲突。序列计算不稳定性指数 57.25，实测稳定性待验证。\n')
m=read(stage/'FINAL_PREFLIGHT.json')
m.update(rows=5,added=[cid],summary_chars=len(s.read_text()),previous_version=source.name,uploaded=False,submitted=False,official_novelty='unverified',round_diagnostics='ROUND_DIAGNOSTICS.json',round_novelty_sources=[str((e/'partial5-augmented-novelty.json').relative_to(Path.cwd()))])
write(stage/'FINAL_PREFLIGHT.json',m)
(stage/'README.md').write_text('IL‑7Rα 本地草稿 v14，共 5 条。新增一条独立骨架备选。评分、局部性质及参考库核验见本目录报告。\n')
(stage/'SHA256SUMS').write_text(''.join(f'{sha(x)}  {x.name}\n' for x in sorted(stage.iterdir()) if x.is_file() and x.name!='SHA256SUMS'))
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=stage,check=True)
stage.rename(target)
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=target,check=True)
print(target, '5 rows', role)
