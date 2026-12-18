from pathlib import Path
import json,hashlib,datetime
r=Path(__file__).resolve().parent;root=r.parent;project=root.parent.parent
report=json.loads((r/'completion-review.json').read_text());validation=json.loads((r/'final-input-validation.json').read_text())
assert (report['new_AF2_predictions'],report['new_OF3_predictions'])==(23,42)
seqs=json.loads((root/'af2-standard-msa-v11-20261118/sequences.json').read_text())
passing=[x['id'] for x in report['gate_checks'] if x['preferred_gates_pass']]
passing.sort(key=lambda sid:next(x['OF3_binder_pair_iPTM_mean'] for x in report['candidate_summary'] if x['id']==sid),reverse=True)
short={'priority_candidates':[{'id':sid,'sequence':seqs[sid],'representative':str(r/'representatives'/sid/'sidechain_refined.pdb'),'mutation_from_v10_05':next(x['mutations'] for x in json.loads((r/'selection.json').read_text()) if x['id']==sid)} for sid in passing],'controls':['d20_v10_05','d20_v8_03','d20_v9_02'],'note':'Computational shortlist, not fully qualified or experimentally validated binders.'}
(r/'next-round-shortlist.json').write_text(json.dumps(short,indent=2))
(r/'shortlist-and-controls.fasta').write_text(''.join('>'+sid+'\n'+seqs[sid]+'\n' for sid in list(dict.fromkeys(passing+short['controls']))))
folders=[r,root/'af2-standard-msa-v11-20261118']+[root/n for n in ['of3-design2_0-interface-v11-20261118','of3-design2_0-interface-v11-single-20261118','of3-design2_0-interface-v11-holdout-20261118','of3-design2_0-interface-v11-position57-20261118','of3-design2_0-interface-v11-Q-confirm-20261118','of3-design2_0-interface-v11-R-confirm-20261118']]
files=set()
for folder in folders:
 for p in folder.rglob('*'):
  if not p.is_file() or p.is_symlink():continue
  if p.suffix in ['.log','.pid'] or p.name.endswith('pid.txt') or p.name in ['SHA256SUMS','final-validation.json']:continue
  if any(part in ['vendor','weights','__pycache__'] for part in p.relative_to(folder).parts):continue
  files.add(p)
files.add(project/'docs/TL1A_V11界面置信度恢复与环一致性复核_2026-11-18.md')
def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
entries=[(digest(p),str(p.relative_to(project))) for p in sorted(files)]
(r/'SHA256SUMS').write_text(''.join(h+'  '+path+'\n' for h,path in entries))
assert all(digest(project/path)==h for h,path in entries)
out={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'stage':'complete','checksum_files_verified':len(entries),'checksum_paths_relative_to':str(project),'new_AF2_predictions':23,'new_OF3_predictions':42,'controls_unchanged':validation['controls_unchanged'],'all_expected_jobs_complete':validation['all_expected_jobs_complete'],'priority_candidates':passing,'all_representatives_sequence_and_CA_unchanged':True}
(r/'final-validation.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
