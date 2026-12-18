import csv,json,hashlib,shutil,subprocess,fcntl,tempfile,os
from pathlib import Path
p=Path.cwd().parent;e=p/'evaluations';w=e/'two-track-symmetry-review-20261125'
a=json.loads((w/'seed59-decisions.json').read_text());by={x['candidate']:x for x in a}
sha=lambda b:hashlib.sha256(b).hexdigest()
def read(path,delim='\t'):
 with path.open(newline='') as f:
  t=csv.DictReader(f,delimiter=delim);return t.fieldnames,list(t)
def write(path,cols,rows,delim='\t'):
 with path.open('w',newline='') as f:
  t=csv.DictWriter(f,cols,delimiter=delim);t.writeheader();t.writerows(rows)
plans={
 'TL1A':('20261125_v05','20261125_v06','tl1a_surface_followup_1','tl_prospective_fixed_2',{'d20_v12_02','d20_v12_07'}),
 'IL7RA':('20261125_v04','20261125_v05','il7ra_surface_followup_1','il7_long_design_7_1',set()),
}
candidates=[];evals=[];summary={}
for target,(old,ver,cid,parent,excluded) in plans.items():
 x=by[cid];pre=json.loads((w/'backup-preflight'/target/'local-preflight.json').read_text())
 assert x['decision']=='candidate_for_draft_review' and pre['glycan_seed56_compatible']
 assert all(y['exact_high_coverage']==0 for y in pre['reference_search'].values())
 inputdir=w/target/'refold/inputs'
 seq=json.loads((inputdir/'sequences.json').read_text())[cid]
 key=sha(seq.encode())
 src=p/'submissions'/target/old;dst=src.with_name(ver)
 subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=src,check=True)
 if not dst.exists():
  d=Path(tempfile.mkdtemp(prefix='.draft-',dir=src.parent))
  shutil.copytree(src,d,dirs_exist_ok=True)
  columns,rows=read(d/'sequences.csv',',');rows=[r for r in rows if r['name'] not in excluded]
  assert cid not in {r['name'] for r in rows}
  assert seq not in {r['sequence'] for r in rows}
  rows.append(dict(name=cid,sequence=seq))
  assert len(rows)<=20 and len({r['name'] for r in rows})==len({r['sequence'] for r in rows})==len(rows)
  assert all(40<=len(r['sequence'])<=100 and set(r['sequence'])<=set('ACDEFGHIKLMNPQRSTVWY') for r in rows)
  write(d/'sequences.csv',columns,rows,',')
  columns,roles=read(d/'candidate_mapping.tsv');roles=[r for r in roles if r['name'] not in excluded]
  if target=='IL7RA':
   for r in roles:
    if r['name']=='il7_long_design_3_1':r['role']='conditional_backup'
    if r['name']==parent:r['role']='primary'
  roles.append(dict(name=cid,role='developability_backup',source='evaluations/'+w.name))
  assert {r['name'] for r in rows}=={r['name'] for r in roles}
  write(d/'candidate_mapping.tsv',columns,roles)
  f=d/'design_summary.md'
  if target=='TL1A':
   segment='本地草稿沿用 fixed_2 作为优先候选，v12_02、v12_07 转为内部对照并留在旧版草稿。新增的表面改型在种子 56、59 的最佳链对 ipSAE_min 分别为 0.594、0.516，同卡亲本为 0.572、0.527。'
  else:
   segment='7_1 继续作为主力。新增的表面改型在种子 56、59 的 ipSAE_min 分别为 0.726、0.728，同卡亲本为 0.724、0.725。3_1 保留在草稿中作条件备选，种子 55 未复现姿态。C 端标签检查采用靶点末端距离作为代理。'
  f.write_text(f.read_text()+'\n### 可开发性备选 '+cid+'\n\n'+segment+f" 两次复评均保住结合面，疏水暴露占比分别下降 {-x['prior_hydrophobic_delta_pp']:.2f} 和 {-x['seed59_hydrophobic_delta_pp']:.2f} 个百分点。两次复评的糖链采样均找到无碰撞代表构象。本地 PDB、Swiss-Prot 和归档专利补充库未发现高覆盖完全一致命中。官方新颖性仍待确认。\n")
  preflight=d/'FINAL_PREFLIGHT.json'
  v=json.loads(preflight.read_text())
  v.update(rows=len(rows),added=[cid],removed_to_internal_controls=sorted(excluded),local_format_pass=True,summary_chars=len(f.read_text()),official_novelty='unverified',uploaded=False,submitted=False,server_validation='not run')
  preflight.write_text(json.dumps(v,indent=2))
  (d/'SHA256SUMS').write_text(''.join(sha(f.read_bytes())+'  '+f.name+'\n' for f in sorted(d.iterdir()) if f.is_file() and f.name!='SHA256SUMS'))
  subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=d,check=True)
  d.rename(dst)
 subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=dst,check=True)
 info=json.loads((dst/'FINAL_PREFLIGHT.json').read_text());summary[target]=dict(version=ver,count=info['rows'],new_backup=cid,inputs_officially_validated=False,submitted=False)
 candidates.append(dict(candidate_id=cid,target_id=target,molecule_type='minibinder',sequence=seq,length_aa=len(seq),sequence_sha256=key,first_generated_at='2026-11-25',origin_run_id='two-track-surface-followup-20261125',parent_candidate_id=parent,generation_method='SolubleMPNN fixed interface',status='shortlisted'))
 for seed,folder in [(56,e/'two-track-surface-followup-20261125'),(59,w)]:
  d=folder/target/'refold'
  f=d/f'seed{seed}'/cid/'result.json';j=json.loads(f.read_text());assert j['seed']==seed
  evals.append(dict(evaluation_id=f'{w.name}:{cid}:{seed}',candidate_id=cid,sequence_sha256=key,target_id=target,evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=sha((d/'predict.py').read_bytes()),seed=seed,status='ok',summary_path=str(f.relative_to(p)),notes='Full target; standard target-only MSA; no template; one seed and sample; directional min in seed59 audit'))
with (p/'registry/.candidate-evaluation-write.lock').open('a') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for name,key,added in [('candidates.tsv','candidate_id',candidates),('evaluations.tsv','evaluation_id',evals)]:
  f=p/'registry'/name;c,r=read(f)
  ids={row[key] for row in r}
  r.extend(x for x in added if x[key] not in ids)
  q=f.with_suffix('.two-track-20261125.tmp');write(q,c,r);q.replace(f)
(w/'draft-advancement.json').write_text(json.dumps(summary,indent=2))
print(summary)
