from pathlib import Path
import json,hashlib,datetime,pickle
import numpy as np
r=Path(__file__).resolve().parent;b=r.parent
assert (r/'validation-complete.json').exists()
assert all(x['fixed_and_sequence_masks_verified'] and x['actual_donor_flags']==1 and x['actual_acceptor_flags']==1 for x in json.loads((r/'input-audit.json').read_text()))
plan=json.loads((r/'plan.json').read_text());af=Path(plan['AF2']['path']);of=Path(plan['OF3']['path']);seqs=plan['sequences'];n=len(seqs);newn=len(plan['prediction_sequences']);newaf=af;newof=of
for seed in [2001,2002]:
 d=r/('rfd3-seed'+str(seed));assert json.loads((d/'status.json').read_text())['stage']=='complete' and len(list(d.glob('*.cif.gz')))==6
direct=json.loads((r/'direct-polar-summary.json').read_text());assert len(direct)==16
assert all(x['constraints_removed_before_scoring'] for x in direct)
assert json.loads((r/'final-polar-status.json').read_text())['stage']=='complete'
selected=json.loads((r/'selected-complex.json').read_text());assert selected and all(x['fold_gate_pass'] and x['final_polar_gate_pass'] for x in selected)
parents={x['case_id']:x for x in json.loads((r/'cases.json').read_text())}
for x in selected:
 p=parents[x['case_id']]
 assert len(x['sequence'])==80 and all(x['sequence'][i-1]==p['sequence'][i-1] for i in x['fixed_positions'])
 assert x['final_polar_metrics']['matched_requested_sites']==2
core_audit=json.loads((r/'fold-core-audit.json').read_text())
for x in selected:
 checks=[z for z in core_audit if z['id']==x['id']]
 assert len(checks)==2 and all(z['fixed_core_CA_RMSD_A']<2 and z['fixed_beta_positions_predicted_beta']==z['fixed_beta_positions'] for z in checks)
oldseqs=json.loads((b/'beta-validation-v15-20261119/plan.json').read_text())['sequences']
for sid in ['d20_v12_02','d20_v12_07','alt80_design_3_0']:assert seqs[sid]==oldseqs[sid]
mono=json.loads((r/'fold-screen/results.json').read_text());foldsel=json.loads((r/'fold-screen-selection.json').read_text());assert len(mono)==2*(len(foldsel)+3)
for x in selected:
 rr=[y for y in mono if y['id']==x['id']];assert {y['model'] for y in rr}=={'model_1','model_3'}
 assert all(y['pLDDT']>=80 and y['CA_RMSD_to_design_A']<=2.5 and y['beta_residues']>=20 and y['beta_residues']>y['helix_residues'] for y in rr)
assert all(hashlib.sha256((d/'target.a3m').read_bytes()).hexdigest()==plan['standard_target_MSA_sha256'] for d in [af,of])
audits=[]
for sid,seq in seqs.items():
 af=newaf if sid in plan['prediction_sequences'] else b/'af2-independent-beta-v16-20261119'
 of=newof if sid in plan['prediction_sequences'] else b/'of3-independent-beta-v16-20261119'
 a=json.loads((af/sid/'input-audit.json').read_text());assert a['sequence']==seq and a['lengths']==[180,180,180,80] and a['MSA_input_rows']==1024 and a['template_atom_mask_sum']==0 and a['msa_sha256']==plan['standard_target_MSA_sha256']
 with (af/sid/'features.pkl').open('rb') as f:features=pickle.load(f)
 bm=features['msa'][:,540:];nongap=np.any(bm!=21,axis=1);unique=np.unique(bm[nongap],axis=0);assert len(unique)==1 and np.array_equal(unique[0],bm[0])
 results=json.loads((af/sid/'results.json').read_text());assert {x['model'] for x in results}=={'model_1','model_3'}
 for x in results:
  d=np.load(af/sid/(x['model']+'.npz'));assert d['pae_angstrom'].shape==(620,620) and d['plddt'].shape==(620,) and np.isfinite(d['pae_angstrom']).all() and np.isfinite(d['plddt']).all()
 req=json.loads((of/(sid+'.json')).read_text());status=json.loads((of/(sid+'.server-status.json')).read_text());health=json.loads((of/(sid+'.backend-health.json')).read_text());manifest=json.loads((of/(sid+'.manifest.json')).read_text())
 assert health['code_commit']==plan['OF3']['backend_revision']
 assert req['seeds']==[42,43,44,45] and req['num_samples']==1 and req['chains'][-1]['sequence']==seq
 assert status['status']=='completed' and status['options']['use_templates'] is False
 chains=list(status['query_summary']['queries'].values())[0]['chains'];assert [x['sequence'] for x in chains]==[x['sequence'] for x in req['chains']]
 assert all(plan['standard_target_MSA_sha256'] in x['main_msa_file_paths'][0] for x in chains[:3])
 assert {x['seed'] for x in manifest['samples']}=={42,43,44,45}
 for sample in manifest['samples']:
  for k in ['structure','confidence','mapping','summary']:assert (Path(manifest['output_dir'])/sample[k]).is_file()
 audits.append({'id':sid,'chain_lengths':[180,180,180,80],'target_MSA_input_rows':1024,'target_MSA_sha256':a['msa_sha256'],'binder_unique_non_gap_MSA_rows':1,'templates':False,'AF2_models':2,'OF3_seeds':4,'backend_revision_verified':True})
struct=json.loads((r/'structural-review.json').read_text());assert len(struct)==6*n and all(x['sequence_and_mapping_valid'] for x in struct)
assert (r/'sequence-screen/novelty-summary.json').exists()
blind=json.loads((r/'blind-polar-audit.json').read_text());assert len(blind)==6*newn and all(x['no_repacking_or_minimization'] for x in blind)
(r/'input-output-audits.json').write_text(json.dumps(audits,indent=2))
v={'time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'RFD3_generated':12,'RFD3_native_polar_passed':0,'direct_polar_variants':16,'direct_polar_passed':sum(x['polar_gate_pass'] for x in direct),'fold_screen_new_sequences':len(foldsel),'monomer_structures':len(mono),'new_candidates_validated':len(selected),'controls':3,'fresh_AF2_complex_structures':2*newn,'fresh_OF3_complex_structures':4*newn,'reused_V16_control_structures':18,'all_requested_predictions_complete':True,'official_novelty':'not_assessed','experimental_binding':'not_tested'}
(r/'FINAL_VERIFICATION.json').write_text(json.dumps(v,indent=2))
frozen=json.loads((r/'frozen-controls.json').read_text())['entries']
expected={line.split('  ',1)[1]:line.split('  ',1)[0] for line in (b/'independent-beta-v16-20261119/SHA256SUMS').read_text().splitlines()}
integrity=[]
for entry in frozen:
 for name in ['model.pdb','confidence.json','model_10_10.txt','model_15_15.txt']:
  file=Path(entry['folder'])/name;key=str(file.relative_to(b));digest=hashlib.sha256(file.read_bytes()).hexdigest()
  assert expected[key]==digest,(entry['id'],name)
  integrity.append({'path':str(file),'sha256':digest,'matches_frozen_V16_manifest':True})
(r/'frozen-control-integrity.json').write_text(json.dumps(integrity,indent=2))
entries=[]
for directory in [r,newaf,newof]:
 for p in sorted(directory.rglob('*')):
  if not p.is_file() or p.is_symlink() or p.name=='SHA256SUMS' or p.suffix=='.log' or p.name.startswith(('monitor','progress','pipeline-status')) or any(x.endswith('-tmp') for x in p.parts):continue
  h=hashlib.sha256()
  with p.open('rb') as f:
   for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
  entries.append(h.hexdigest()+'  '+str(p.relative_to(b)))
(r/'SHA256SUMS').write_text('\n'.join(entries)+'\n')
print(json.dumps({**v,'manifest_files':len(entries)}))
