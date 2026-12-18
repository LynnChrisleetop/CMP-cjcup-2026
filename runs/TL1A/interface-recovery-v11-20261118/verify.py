from pathlib import Path
import json,pickle,hashlib,datetime
import numpy as np
r=Path(__file__).resolve().parent;root=r.parent;af=root/'af2-standard-msa-v11-20261118'
seqs=json.loads((af/'sequences.json').read_text());parent=seqs['d20_v10_05'];items=json.loads((r/'selection.json').read_text())
msa_hash=hashlib.sha256((af/'target.a3m').read_bytes()).hexdigest();assert msa_hash=='d85b07f9400f620a400e9d830564436a9b27e0b2f9935e975e4beafb6238a370'
checks=[];nmodels=0
for item in items:
 sid=item['id'];p=af/sid;expected=5 if sid in ['d20_v11_05','d20_v11_06','d20_v11_07'] else 2
 state=json.loads((p/'status.json').read_text());assert state['stage']=='complete'
 rows=json.loads((p/'results.json').read_text());assert len(rows)==expected;nmodels+=len(rows)
 seq=seqs[sid];assert len(seq)==80 and seq[53:55]=='PP' and seq[:51]==parent[:51]
 f=pickle.loads((p/'features.pkl').read_bytes());non=(f['msa']!=21)&(f['msa_mask']>0)
 bind=f['msa'][non[:,492:].any(1),492:];assert len(np.unique(bind,axis=0))==1
 audit=json.loads((p/'input-audit.json').read_text());assert audit['msa_sha256']==msa_hash and audit['MSA_input_rows']==1024 and audit['template_atom_mask_sum']==0
 for x in rows:
  assert x['seed']==42 and x['recycles']==6
  z=np.load(p/(x['model']+'.npz'));assert z['plddt'].shape==(572,) and np.isfinite(z['plddt']).all() and np.isfinite(z['pae_angstrom']).all()
  assert (p/(x['model']+'.pdb')).stat().st_size>10000
 checks.append({'id':sid,'models':len(rows),'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest(),'changed_positions':[i+1 for i,(a,b) in enumerate(zip(seq,parent)) if a!=b],'binder_unique_MSA_sequences':1,'MSA_shape':list(f['msa'].shape)})
assert nmodels==23
for sid,x in json.loads((r/'controls.json').read_text()).items():
 assert hashlib.sha256((Path(x['source'])/'results.json').read_bytes()).hexdigest()==x['results_sha256']
ofchecks=[];samples=0
for folder in ['of3-design2_0-interface-v11-20261118','of3-design2_0-interface-v11-single-20261118','of3-design2_0-interface-v11-holdout-20261118','of3-design2_0-interface-v11-position57-20261118','of3-design2_0-interface-v11-Q-confirm-20261118','of3-design2_0-interface-v11-R-confirm-20261118']:
 p=root/folder;assert json.loads((p/'status.json').read_text())['stage']=='complete'
 assert hashlib.sha256((p/'target.a3m').read_bytes()).hexdigest()==msa_hash
 for mf in p.glob('*.manifest.json'):
  sid=mf.name.replace('.manifest.json','');req=json.loads((p/(sid+'.json')).read_text())
  assert req['chains'][3]['sequence']==seqs[sid] and req['chains'][3]['msa_mode']=='single_sequence'
  assert all(c['msa_mode']=='precomputed' and c['msa_file']=='target.a3m' for c in req['chains'][:3])
  m=json.loads(mf.read_text());samples+=len(m['samples']);loc=Path(m['output_dir'])
  assert sorted(x['seed'] for x in m['samples'])==sorted(req['seeds'])
  for sample in m['samples']:
   for key in ['structure','confidence','mapping','summary']:assert (loc/sample[key]).stat().st_size>0
  ofchecks.append({'id':sid,'directory':folder,'seeds':req['seeds'],'samples':len(m['samples'])})
assert samples==42
merged=json.loads((af/'d20_v11_05/chunk-merge.json').read_text());assert merged['input_features_exactly_equal']
result={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'stage':'passed','new_AF2_predictions':nmodels,'new_OF3_predictions':samples,'AF2':checks,'OF3':ofchecks,'target_MSA_sha256':msa_hash,'controls_unchanged':True,'all_expected_jobs_complete':True,'AF2_chunk_inputs_exactly_equal':True}
(r/'final-input-validation.json').write_text(json.dumps(result,indent=2));print(json.dumps({'stage':'passed','AF2':nmodels,'OF3':samples,'controls_unchanged':True}))
