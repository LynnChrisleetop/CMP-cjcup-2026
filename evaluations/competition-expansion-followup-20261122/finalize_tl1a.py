from pathlib import Path
import csv,json,subprocess,sys,time,hashlib
r=Path(__file__).resolve().parent
p=r.parents[1]
q=r/'TL1A'
def read(f):return json.loads(f.read_text())
for _ in range(180):
 f=q/'status-47.json'
 if f.exists():
  try:s=read(f)['stage']
  except json.JSONDecodeError:s='writing'
  if s=='complete':break
  if s=='failed':raise RuntimeError('L78N inference failed')
 time.sleep(10)
else:raise TimeoutError('TL1A second seed')
subprocess.run([sys.executable,str(q/'audit.py')],check=True)
x=read(q/'audit.json')
dev={z['id']:z for z in read(q/'developability.json')['rows']}
nov={z['id']:z for z in read(q/'sequence-screen/novelty-summary.json')['rows']}
base=dev['alt80_design_3_0']
dec=[]
add=[]
for a in x['rows']:
 sid=a['id'];rows=a['results'];z=dev[sid]
 assert len(rows)==2
 pose=all(v['pose_A']<=1 and v['jaccard']>=.85 and not v['hard_overlap'] for v in rows)
 clear=all(v['glycan_clear'] for v in rows)
 dx=[u['glycan_min_A']-g for u,g in zip(rows,(6.450771994648638,6.724076221240157))]
 gain=all(v['ipSAE10']>=v['parent_ipSAE10'] for v in rows) and min(dx)>=.25 and z['instability_index_proxy']<=base['instability_index_proxy']+2
 devgain=z['hydrophobic_SASA_fraction']<=base['hydrophobic_SASA_fraction']-.01 and z['instability_index_proxy']<=base['instability_index_proxy']+.01 and min(dx)>=-.5 and all(v['ipSAE10']>=v['parent_ipSAE10']-.02 for v in rows)
 novelty=not any(nov[sid][k]['high_similarity_alerts'] for k in ('pdb','swissprot','patent'))
 promoted=pose and clear and novelty and not z['N_glyco_sequons_1based'] and (gain or devgain)
 if promoted:add.append(sid)
 dec.append(dict(id=sid,pose=pose,representatives_clear=clear,glycan_delta_A=dx,novelty_local=novelty,improved_binding_proxy=gain,improved_developability_proxy=devgain,added_to_draft=promoted,solvent_exposed_hydrophobic_fraction=z['hydrophobic_SASA_fraction'],instability_proxy=z['instability_index_proxy'],models=rows))
(q/'decisions.json').write_text(json.dumps(dec,indent=2))
origin=p/'submissions/TL1A/20261121_v03'
dest=origin.parent/'20261122_v04'
if add:
 dest.mkdir()
 with (origin/'sequences.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
 allseq=read(q/'sequences.json')
 rows.extend(dict(name=s,sequence=allseq[s]) for s in add)
 assert len(rows)<=20 and len({y['sequence'] for y in rows})==len(rows)
 with (dest/'sequences.csv').open('w',newline='') as f:
  a=csv.DictWriter(f,['name','sequence']);a.writeheader();a.writerows(rows)
 summary=(origin/'design_summary.md').read_text()
 summary+='\n\n## alt80 小批复核\n\n保留原三条候选，加入 '+ '、'.join(add)+'。新增设计来自团队自身 alt80 亲本。使用 TL1A 野生型 180 aa 三聚体与标准靶点 MSA、无模板、binder 单序列的默认 ESMFold2 seed 46/47 复核原姿态。以晶体共价链接糖链做 N133 显式空间检查，同时检查表面疏水暴露、序列性质与本地新颖性参考库。结果均属本地筛查，实际糖型与亲和力待核实。\n'
 assert len(summary)<=8000
 (dest/'design_summary.md').write_text(summary,encoding='utf-8')
 (dest/'candidate_mapping.tsv').write_text((origin/'candidate_mapping.tsv').read_text()+''.join(f'{s}\talt80_single_site\tevaluations/{r.name}/TL1A/decisions.json\n' for s in add))
 (dest/'FINAL_PREFLIGHT.json').write_text(json.dumps(dict(rows=len(rows),added=add,summary_chars=len(summary),local_format_pass=True,official_novelty='unverified',uploaded=False,submitted=False,server_validation='not run'),indent=2))
 m=dest/'SHA256SUMS';m.write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n' for f in sorted(dest.iterdir()) if f!=m))
 subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=dest,check=True)
print(add)
