from pathlib import Path
import json,shutil,sys,hashlib
r=Path(__file__).resolve().parent;b=r.parent;v15=b/'beta-validation-v15-20261119'
chosen=json.loads((r/'selected-complex.json').read_text());assert chosen,'No folding-qualified candidate; do not run complexes blindly'
assert all(x['fold_gate_pass'] for x in chosen)
af=b/'af2-independent-beta-v16-20261119';of=b/'of3-independent-beta-v16-20261119'
af.mkdir(exist_ok=True);of.mkdir(exist_ok=True)
old=json.loads((v15/'plan.json').read_text());seqs={x['id']:x['sequence'] for x in chosen}
for sid in ['d20_v12_02','d20_v12_07','alt80_design_3_0']:seqs[sid]=old['sequences'][sid]
for n in ['run_standard.py','worker.py','target.fasta','target.a3m']:shutil.copy2(b/'af2-beta-v15-20261119'/n,af/n)
for n in ['vendor','weights']:
 if not (af/n).exists():(af/n).symlink_to((b/'af2-beta-v15-20261119'/n).resolve(),target_is_directory=True)
(af/'sequences.json').write_text(json.dumps(seqs,indent=2));(r/'sequences.json').write_text(json.dumps(seqs,indent=2));(r/'candidates.fasta').write_text(''.join('>'+k+'\n'+v+'\n' for k,v in seqs.items()))
sys.path.insert(0,'/pyg-vepfs/public/qlw/openfold3')
from of3_cli.api import check_health
health=check_health();assert health['status']=='ok';(of/'backend-health-before.json').write_text(json.dumps(health,indent=2))
for n in ['run_of3.py','analyze_of3.py','target.fasta','target.a3m']:shutil.copy2(b/'of3-beta-v15-postdeploy-20261119'/n,of/n)
p=of/'run_of3.py';s=p.read_text().replace('source-sha256:a0f267b02688aeb1e854018d279ae52222a9cf5b99de6b54ed0cb42ca5574e23',health['code_commit']);p.write_text(s)
items=[{'id':sid,'sequence':seq,'role':'new independent beta' if sid.startswith('v16') else 'fresh retained control'} for sid,seq in seqs.items()]
(of/'selection.json').write_text(json.dumps(items,indent=2))
for x in items:
 body=json.loads((b/'of3-beta-v15-postdeploy-20261119/v14_rfd3_alt_01.json').read_text());body['name']='TL1A_independent_beta_v16_'+x['id'];body['chains'][-1]['sequence']=x['sequence'];(of/(x['id']+'.json')).write_text(json.dumps(body,indent=2))
plan=json.loads((r/'plan.json').read_text());plan.update(sequences=seqs,new_candidates=chosen,AF2={'path':str(af),'models':[1,3],'seed':42,'recycles':6},OF3={'path':str(of),'seeds':[42,43,44,45],'backend_revision':health['code_commit']})
(r/'plan.json').write_text(json.dumps(plan,indent=2))
(r/'sources').mkdir(exist_ok=True);shutil.copy2(v15/'sources/ipsae-pinned.py',r/'sources/ipsae-pinned.py')
for n in ['score_ipsae.py','review_structures.py']:
 s=(v15/n).read_text().replace('af2-beta-v15-20261119',af.name).replace('of3-beta-v15-postdeploy-20261119',of.name);(r/n).write_text(s)
s=(v15/'monitor.py').read_text().replace('n_af==14 and n_of==28',f'n_af=={len(seqs)*2} and n_of=={len(seqs)*4}').replace("'AF2':14,'OF3':28",f"'AF2':{len(seqs)*2},'OF3':{len(seqs)*4}")
(r/'monitor.py').write_text(s);shutil.copy2(v15/'screen_sequences.py',r/'screen_sequences.py')
for d in [af,of]:assert hashlib.sha256((d/'target.a3m').read_bytes()).hexdigest()==plan['standard_target_MSA_sha256']
print('prepared',len(chosen),'new candidates +3 controls',flush=True)
