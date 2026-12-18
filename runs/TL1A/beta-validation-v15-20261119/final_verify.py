from pathlib import Path
import json,hashlib,datetime
import numpy as np
r=Path(__file__).resolve().parent;b=r.parent
msahash='5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0'
revision='source-sha256:a0f267b02688aeb1e854018d279ae52222a9cf5b99de6b54ed0cb42ca5574e23'
checks=[]
for review,n in [(r,7),(b/'beta-rescue-review-v15-20261119',2)]:
 assert (review/'validation-complete.json').exists(),review
 plan=json.loads((review/'plan.json').read_text());seqs=plan['sequences'];assert len(seqs)==n
 af=Path(plan['AF2']['path']);of=Path(plan['OF3']['path'])
 for d in [af,of]:assert hashlib.sha256((d/'target.a3m').read_bytes()).hexdigest()==msahash
 for sid,seq in seqs.items():
  audit=json.loads((af/sid/'input-audit.json').read_text())
  assert audit['msa_sha256']==msahash and audit['sequence']==seq
  assert audit['lengths']==[180,180,180,80] and audit['template_atom_mask_sum']==0
  results=json.loads((af/sid/'results.json').read_text())
  assert {x['model'] for x in results}=={'model_1','model_3'}
  for row in results:
   data=np.load(af/sid/(row['model']+'.npz'));assert data['pae_angstrom'].shape==(620,620) and data['plddt'].shape==(620,)
   assert np.isfinite(data['pae_angstrom']).all() and np.isfinite(data['plddt']).all()
  health=json.loads((of/(sid+'.backend-health.json')).read_text());assert health['code_commit']==revision
  req=json.loads((of/(sid+'.json')).read_text());assert req['seeds']==[42,43,44,45] and req['num_samples']==1
  assert req['chains'][-1]['sequence']==seq and req['chains'][-1]['msa_mode']=='single_sequence'
  status=json.loads((of/(sid+'.server-status.json')).read_text());assert status['status']=='completed'
  assert status['options']['use_templates'] is False
  queries=list(status['query_summary']['queries'].values());assert len(queries)==1
  chains=queries[0]['chains'];assert [x['sequence'] for x in chains]==[req['chains'][i]['sequence'] for i in range(4)]
  assert all(msahash in c['main_msa_file_paths'][0] for c in chains[:3])
  manifest=json.loads((of/(sid+'.manifest.json')).read_text());assert {x['seed'] for x in manifest['samples']}=={42,43,44,45}
  for sample in manifest['samples']:
   for k in ['structure','confidence','summary','mapping']:assert (Path(manifest['output_dir'])/sample[k]).is_file()
  checks.append({'id':sid,'AF2_models':2,'OF3_seeds':4,'sequence_MSA_revision_outputs_verified':True})
 rows=json.loads((review/'structural-review.json').read_text());assert len(rows)==n*6 and all(x['sequence_and_mapping_valid'] for x in rows)
mono=json.loads((r/'fold-rescue/monomer-results.json').read_text());assert len(mono)==24
for review in [r,b/'beta-rescue-review-v15-20261119']:
 assert (review/'sequence-screen/novelty-summary.json').exists()
out={'time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'fresh_complex_structures':54,'monomer_screen_structures':24,'predeployment_archived_complex_structures':8,'original_panel':7,'rescue_panel':2,'input_output_checks':checks,'all_required_predictions_complete':True,'experimental_binding_validated':False,'official_novelty_pass':False}
(r/'FINAL_VERIFICATION.json').write_text(json.dumps(out,indent=2))
dirs=[r,b/'beta-rescue-review-v15-20261119',b/'af2-beta-v15-20261119',b/'af2-beta-rescue-v15-20261119',b/'of3-beta-v15-20261119',b/'of3-beta-v15-postdeploy-20261119',b/'of3-beta-rescue-v15-20261119']
entries=[]
for root in dirs:
 for p in sorted(root.rglob('*')):
  if not p.is_file() or p.is_symlink() or p.name=='SHA256SUMS' or any(part.endswith('-tmp') for part in p.parts):continue
  if p.suffix=='.log' or p.name.startswith('progress') or p.name.startswith('monitor'):continue
  h=hashlib.sha256()
  with p.open('rb') as f:
   for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
  entries.append(h.hexdigest()+'  '+str(p.relative_to(b)))
(r/'SHA256SUMS').write_text('\n'.join(entries)+'\n')
print(json.dumps({'verified_cases':len(checks),'fresh_complex_structures':54,'monomer_structures':24,'manifest_files':len(entries)}))
