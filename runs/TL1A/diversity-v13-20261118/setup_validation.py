from pathlib import Path
import json,sys,shutil,hashlib,subprocess,os
r=Path(__file__).resolve().parent;runs=r.parent
arm=sys.argv[1]
assert json.loads((r/arm/'status.json').read_text())['stage']=='complete'
subprocess.run([sys.executable,str(r/'review_generated.py')],check=True,stdout=subprocess.DEVNULL)
allrows=json.loads((r/'generated-review.json').read_text())
items=[x for x in allrows if x['arm']==arm and x['stage']=='intermediate_designs_inverse_folded']
assert len(items)==8,(arm,len(items))
# Predeclared selection: first native inverse-fold sequence per geometrically viable backbone.
# Alternate-site arm additionally requires low generated epitope overlap; all predictions remain blind to coordinates.
raw={x['id']:x for x in allrows if x['stage']=='intermediate_designs'}
sel=[x for x in items if x['id'].endswith('_0') and x['geometry_triage_pass'] and (arm!='alternate80' or raw[x['id'].rsplit('_',1)[0]]['old_epitope_position_jaccard']<=.2)]
assert len({x['id'] for x in sel})==len(sel)
dest=r/'validation-selection';dest.mkdir(exist_ok=True)
(dest/(arm+'.json')).write_text(json.dumps({'arm':arm,'rule':'native IFold index0 per viable backbone; alternate-site FULL-ATOM RAW generated Jaccard<=0.2; index1 reserved for rescue, no confidence cherry-picking','selected':sel,'not_initially_selected':[x['id'] for x in items if x not in sel]},indent=2))
af=runs/'af2-diversity-v13-20261118'
seqfile=af/'sequences.json'
seqs=json.loads(seqfile.read_text()) if seqfile.exists() else {}
seqs.update({x['id']:x['binder_sequence'] for x in items})
tmp=af/'sequences.tmp';tmp.write_text(json.dumps(seqs,indent=2));tmp.replace(seqfile)
of=runs/('of3-diversity-v13-'+arm+'-20261118');of.mkdir(exist_ok=True)
old=runs/'of3-interface-consensus-v12-transfer-20261118'
for f in ['run_of3.py','analyze_of3.py']:shutil.copy2(old/f,of/f)
for f in ['target.fasta','target.a3m']:shutil.copy2(af/f,of/f)
target=(af/'target.fasta').read_text().splitlines()[1]
for x in sel:
 chains=[{'chain_id':ch,'role':'target','sequence':target,'msa_mode':'precomputed','msa_file':'target.a3m'} for ch in 'ABC']
 chains.append({'chain_id':'D','role':'binder','sequence':x['binder_sequence'],'msa_mode':'single_sequence'})
 (of/(x['id']+'.json')).write_text(json.dumps({'schema_version':'1.0','name':'TL1A_v13_'+x['id'],'chains':chains,'seeds':[42,43],'num_samples':1},indent=2))
(of/'selection.json').write_text(json.dumps([{'id':x['id'],'sequence':x['binder_sequence'],'arm':arm} for x in sel],indent=2))
assert hashlib.sha256((of/'target.a3m').read_bytes()).hexdigest()=='5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0'
print(json.dumps({'arm':arm,'ids':[x['id'] for x in sel],'of3':str(of)},indent=2))
