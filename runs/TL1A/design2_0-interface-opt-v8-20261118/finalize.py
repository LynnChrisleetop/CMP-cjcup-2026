from pathlib import Path
import json,subprocess,hashlib,datetime
r=Path(__file__).resolve().parent
root=r.parent
assert json.loads((r/'boltz2_top2/status.json').read_text())['stage']=='complete'
for sid in ['d20_v8_03','d20_v8_04']:
 for sub,ext in [('fold_out_npz','.npz'),('refold_cif','.cif')]:
  f=r/'boltz2_top2/inputs'/sub/(sid+ext);assert f.exists() and f.stat().st_size>0,str(f)
subprocess.run(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'summarize_results.py')],check=True,stdout=subprocess.DEVNULL)
bz=json.loads((r/'Boltz2-comparison.json').read_text())
with (r/'completion-review.md').open('a') as f:
 f.write('\n## Final Boltz2 results\n')
 for sid in ['d20_v8_03','d20_v8_04']:
  z=bz[sid];f.write(sid+': binder iPTM '+str(z['design_iptm'])+'; interface PAE A '+str(z['interaction_pae'])+'; binder-to-target ipSAE '+str(z['design_to_target_ipsae'])+'.\n')
 f.write('Both designs completed two samples each. This does not provide independent interface support. Final decision: retain v8_03/v8_04 as OF3 leads only, qualified count zero.\n')
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
(r/'status.json').write_text(json.dumps({'stage':'complete','time':now,'qualified_candidates':0,'primary_computational_lead':'d20_v8_03','secondary_computational_lead':'d20_v8_04','OF3_predictions_this_round_including_parent_controls':16,'AF2_predictions_variants':8,'Boltz2_predictions_top2':4,'cross_model_disagreement':True},indent=2))
checks={}
for folder in [r,root/'design2_0-model-audit-20261118',root/'of3-design2_0-interface-v8-20261118',root/'of3-design2_0-v8-confirm-20261118',root/'of3-design2_0-singleE14K-20261118']:
 for f in folder.rglob('*'):
  if not f.is_file() or f.is_symlink() or f.suffix not in ['.pdb','.cif','.npz','.json','.csv','.md','.py']:continue
  if f.name=='final-checksums.json':continue
  h=hashlib.sha256()
  with f.open('rb') as stream:
   for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
  checks[str(f.relative_to(root))]=h.hexdigest()
(r/'final-checksums.json').write_text(json.dumps(checks,indent=2))
print('Verified output files and saved checksums:',len(checks))
print(json.dumps({sid:{k:bz[sid][k] for k in ['design_iptm','interaction_pae','design_to_target_ipsae']} for sid in ['d20_v8_03','d20_v8_04']}))
