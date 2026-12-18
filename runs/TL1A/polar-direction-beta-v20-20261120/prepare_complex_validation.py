from pathlib import Path
import json,shutil,sys,hashlib
r=Path(__file__).resolve().parent;b=r.parent;v15=b/'beta-validation-v15-20261119';v16=b/'independent-beta-v16-20261119'
assert (v16/'validation-complete.json').exists(),'V16 controls must finish before reuse'
chosen=json.loads((r/'selected-complex.json').read_text());assert chosen and all(x['fold_gate_pass'] for x in chosen)
af=b/'af2-polar-beta-v20-20261120';of=b/'of3-polar-beta-v20-20261120';af.mkdir(exist_ok=True);of.mkdir(exist_ok=True)
prior=json.loads((v16/'plan.json').read_text());newseq={x['id']:x['sequence'] for x in chosen};seqs=dict(newseq);controls={sid:prior['sequences'][sid] for sid in ['d20_v12_02','d20_v12_07','alt80_design_3_0']};seqs.update(controls)
for name in ['run_standard.py','worker.py','target.fasta','target.a3m']:shutil.copy2(b/'af2-independent-beta-v16-20261119'/name,af/name)
for name in ['vendor','weights']:
 if not (af/name).exists():(af/name).symlink_to((b/'af2-independent-beta-v16-20261119'/name).resolve(),target_is_directory=True)
(af/'sequences.json').write_text(json.dumps(newseq,indent=2));(r/'sequences.json').write_text(json.dumps(seqs,indent=2));(r/'candidates.fasta').write_text(''.join('>'+k+'\n'+v+'\n' for k,v in seqs.items()))
sys.path.insert(0,'/pyg-vepfs/public/qlw/openfold3')
from of3_cli.api import check_health
health=check_health();assert health['status']=='ok' and health['code_commit']==prior['OF3']['backend_revision'],'Version changed: fresh controls required'
(of/'backend-health-before.json').write_text(json.dumps(health,indent=2))
for name in ['run_of3.py','analyze_of3.py','target.fasta','target.a3m']:shutil.copy2(b/'of3-independent-beta-v16-20261119'/name,of/name)
items=[{'id':sid,'sequence':seq,'role':'core-preserved polar-pair and orientation optimized beta'} for sid,seq in newseq.items()];(of/'selection.json').write_text(json.dumps(items,indent=2))
for x in items:
 body=json.loads((b/'of3-independent-beta-v16-20261119/v16_bb01_c2.json').read_text());body['name']='TL1A_polar_beta_v20_'+x['id'];body['chains'][-1]['sequence']=x['sequence'];(of/(x['id']+'.json')).write_text(json.dumps(body,indent=2))
plan=json.loads((r/'plan.json').read_text());plan.update(sequences=seqs,prediction_sequences=newseq,new_candidates=chosen,AF2={'path':str(af),'models':[1,3],'seed':42,'recycles':6},OF3={'path':str(of),'seeds':[42,43,44,45],'backend_revision':health['code_commit']},controls_reused_from=str(v16))
(r/'plan.json').write_text(json.dumps(plan,indent=2))
(r/'sources').mkdir(exist_ok=True);shutil.copy2(v15/'sources/ipsae-pinned.py',r/'sources/ipsae-pinned.py')
s=(v15/'score_ipsae.py').read_text().replace('af2-beta-v15-20261119',af.name).replace('of3-beta-v15-postdeploy-20261119',of.name)
s=s.replace("ids=json.loads((runs/'"+af.name+"/sequences.json').read_text())","ids=json.loads((r/'plan.json').read_text())['sequences']")
assert "ids=json.loads((r/'plan.json').read_text())['sequences']" in s
s=s.replace('rows=[]',"frozen=json.loads((runs/'independent-beta-v16-20261119/ipsae/source-index.json').read_text())\nsources.extend([{**x,'reused_frozen_control':True} for x in frozen if x['id'] in ['d20_v12_02','d20_v12_07','alt80_design_3_0']])\nrows=[]",1)
(r/'score_ipsae.py').write_text(s)
s=(v15/'review_structures.py').read_text().replace('af2-beta-v15-20261119',af.name).replace("set(range(163,171))","set(plan['new_epitope_positions'])")
(r/'review_structures.py').write_text(s)
s=(v15/'monitor.py').read_text().replace("for sid in plan['sequences']","for sid in plan['prediction_sequences']").replace('n_af==14 and n_of==28',f'n_af=={len(newseq)*2} and n_of=={len(newseq)*4}').replace("'AF2':14,'OF3':28",f"'AF2':{len(newseq)*2},'OF3':{len(newseq)*4}")
(r/'monitor.py').write_text(s);shutil.copy2(v15/'screen_sequences.py',r/'screen_sequences.py')
frozen=json.loads((v16/'ipsae/source-index.json').read_text());entries=[x for x in frozen if x['id'] in controls];assert len(entries)==18
(r/'frozen-controls.json').write_text(json.dumps({'from':str(v16),'same_MSA_and_AF2_settings':True,'same_OF3_revision':health['code_commit'],'entries':entries,'not_new_predictions_in_V20':True},indent=2))
for d in [af,of]:assert hashlib.sha256((d/'target.a3m').read_bytes()).hexdigest()==plan['standard_target_MSA_sha256']
for name in ['score_ipsae.py','review_structures.py','monitor.py']:compile((r/name).read_text(),str(r/name),'exec')
print('prepared',len(newseq),'new cases +3 reused same-revision controls')

# Preserve the audited stable-core alignment and no-write frozen-score safeguards.
v17=b/'stable-epitope-beta-v17-20261119'
for name in ['score_ipsae.py','review_structures.py']:
 text=(v17/name).read_text().replace('af2-stable-epitope-v17-20261119',af.name).replace('of3-stable-epitope-v17-20261119',of.name)
 (r/name).write_text(text);compile(text,str(r/name),'exec')
