from pathlib import Path
import json,csv,hashlib,tempfile,shutil,subprocess,fcntl
e=Path.cwd();p=e.parent;w=e/'il7ra-independent-pilot-20261125'
a=json.loads((w/'seed60-decision.json').read_text())
assert a['decision']=='independent_draft_backup' and not a['replace_primary']
cid=a['candidate'];seq=json.loads((w/'inputs/sequences.json').read_text())[cid]
h=lambda b:hashlib.sha256(b).hexdigest()
src=p/'submissions/IL7RA/20261125_v05';dst=src.with_name('20261125_v06')
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=src,check=True)
def read(f,delim='\t'):
 with f.open(newline='') as x:
  r=csv.DictReader(x,delimiter=delim);return r.fieldnames,list(r)
def write(f,cols,rows,delim='\t'):
 with f.open('w',newline='') as x:
  r=csv.DictWriter(x,cols,delimiter=delim);r.writeheader();r.writerows(rows)
if not dst.exists():
 d=Path(tempfile.mkdtemp(prefix='.draft-independent-',dir=src.parent));shutil.copytree(src,d,dirs_exist_ok=True)
 f=d/'sequences.csv';c,rows=read(f,',')
 assert len(rows)<20 and not any(x['name']==cid or x['sequence']==seq for x in rows)
 assert 40<=len(seq)<=100 and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
 rows.append(dict(name=cid,sequence=seq));write(f,c,rows,',')
 f=d/'candidate_mapping.tsv';c,labels=read(f)
 labels.append(dict(name=cid,role='independent_backbone_backup',source='evaluations/'+w.name))
 assert {r['name'] for r in rows}=={r['name'] for r in labels}
 write(f,c,labels)
 f=d/'design_summary.md'
 f.write_text(f.read_text()+'\n### 独立生成骨架备选\n\n'+cid+' 为独立生成的 84 aa 骨架，使用 7_1 的已复现靶点区域作为生成条件。标准 ESMFold2 复评在种子 46、60 的 ipSAE_min 分别为 0.772、0.703；同卡 7_1 为 0.714、0.720。按固定表位核心对齐，跨种子 binder Cα RMSD 为 0.91 Å，接触 Jaccard 为 0.90。两个种子都有无碰撞 N182 糖链构象，靶点 C 端到 binder 约 62–63 Å。该距离是标签风险代理。候选疏水残基暴露面积约 25.3–25.4%，高于 7_1 的约 21.2–21.6%，故只作为独立骨架备选。归档本地参考库未见高覆盖完全一致命中，官方检查待确认。\n')
 meta=d/'FINAL_PREFLIGHT.json';o=json.loads(meta.read_text())
 o.update(rows=len(rows),added=[cid],summary_chars=len(f.read_text()),local_format_pass=True,official_novelty='unverified',uploaded=False,submitted=False,server_validation='not run')
 meta.write_text(json.dumps(o,indent=2))
 (d/'SHA256SUMS').write_text(''.join(h(f.read_bytes())+'  '+f.name+'\n' for f in sorted(d.iterdir()) if f.name!='SHA256SUMS' and f.is_file()))
 subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=d,check=True);d.rename(dst)
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=dst,check=True)
key=h(seq.encode())
candidates=[dict(candidate_id=cid,target_id='IL7RA',molecule_type='minibinder',sequence=seq,length_aa=len(seq),sequence_sha256=key,first_generated_at='2026-11-25',origin_run_id=w.name,generation_method='BoltzGen distinct backbone with archived target anchors',status='shortlisted')]
evals=[]
paths=[w/'registry.json',w/'seed60-decision.json',w/'geometry.json',w/'nominees.json',w/'seed46-backup-preflight/local-preflight.json',w/'seed60-backup-preflight/N182-seed60/summary.json']
for seed in (46,60):
 for c in ('il7_long_design_7_1',cid):
  d=w/f'seed{seed}'/c;f=d/'result.json';a=json.loads(f.read_text())
  assert a['seed']==seed and a['samples']==1 and a['templates']==False and a['msa_sha256']=='c4630ca68e05214c08207c09e0913d788d6e05f8a0a7a52c9d615281c004ecba'
  paths.extend([f,d/'model.pdb',d/'confidence-native.npz'])
  if c==cid:evals.append(dict(evaluation_id=f'{w.name}:{cid}:{seed}',candidate_id=cid,sequence_sha256=key,target_id='IL7RA',evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=h((w/'predict.py').read_bytes()),seed=seed,status='ok',summary_path=str(f.relative_to(p))))
with (p/'registry/.candidate-evaluation-write.lock').open('a') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for name,key,data in [('candidates.tsv','candidate_id',candidates),('evaluations.tsv','evaluation_id',evals)]:
  f=p/'registry'/name;fields,rows=read(f);ids={r[key] for r in rows}
  tmp=f.with_suffix('.independent.tmp');write(tmp,fields,rows+[z for z in data if z[key] not in ids]);tmp.replace(f)
(w/'draft-advancement.json').write_text(json.dumps(dict(version=dst.name,rows=json.loads((dst/'FINAL_PREFLIGHT.json').read_text())['rows'],candidate=cid,submitted=False),indent=2))
paths.append(w/'draft-advancement.json')
(w/'pilot-SHA256SUMS').write_text(''.join(h(x.read_bytes())+'  '+str(x)+'\n' for x in paths))
print((w/'draft-advancement.json').read_text())
