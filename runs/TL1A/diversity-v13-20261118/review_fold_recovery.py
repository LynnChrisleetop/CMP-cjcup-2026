from pathlib import Path
import json,itertools,hashlib
import pyrosetta
from pyrosetta.rosetta.protocols.hybridization import TMalign
from pyrosetta.rosetta.core.scoring.dssp import Dssp
r=Path(__file__).resolve().parent
pyrosetta.init('-mute all -ignore_unrecognized_res true -ignore_zero_occupancy false')
refs={}
for f in (r/'control-geometry').glob('*.binder.pdb'):refs[f.name.replace('.binder.pdb','')]=pyrosetta.pose_from_pdb(str(f))
generated={x['id']:x['binder_pdb'] for x in json.loads((r/'generated-review.json').read_text()) if x['stage']=='intermediate_designs_inverse_folded'}
extra=r/'mpnn-validation-selection.json'
if extra.exists():generated.update({x['id']:x['reference_binder_pdb'] for x in json.loads(extra.read_text())['items']})
extra_consensus=r/'alt3-interface-consensus/selection.json'
if extra_consensus.exists():
 for item in json.loads(extra_consensus.read_text()):
  generated[item['id']]=item['reference_binder_pdb']
extra_contact=r/'alt3-contact-probe/selection.json'
if extra_contact.exists():
 for item in json.loads(extra_contact.read_text()):
  generated[item['id']]=item['reference_binder_pdb']
jobs=[]
af=r.parent/'af2-diversity-v13-20261118'
for f in af.glob('*/results.json'):
 for x in json.loads(f.read_text()):jobs.append({'id':f.parent.name,'engine':'AF2','replicate':x['model'],'source':str(f.parent/(x['model']+'.pdb')),'binder':'E'})
index=r/'ipsae/source-index.json'
if index.exists():
 for e in json.loads(index.read_text()):
  if e['engine']=='OF3' and not e.get('reused_frozen_control'):jobs.append({'id':e['id'],'engine':'OF3','replicate':e['replicate'],'source':str(Path(e['folder'])/'model.pdb'),'binder':e['binder']})
folder=r/'predicted-binder-geometry';folder.mkdir(exist_ok=True)
out=r/'independent-fold-review.json';records=json.loads(out.read_text()) if out.exists() else []
for j in jobs:
 digest=hashlib.sha256(Path(j['source']).read_bytes()).hexdigest()
 if any(x['id']==j['id'] and x['engine']==j['engine'] and x['replicate']==j['replicate'] and x['sha256']==digest for x in records):continue
 dest=folder/(j['id']+'_'+j['engine']+'_'+j['replicate']+'.pdb')
 lines=[l for l in Path(j['source']).read_text().splitlines() if l.startswith('ATOM') and l[21]==j['binder']]
 dest.write_text('\n'.join(lines)+'\nEND\n')
 pose=pyrosetta.pose_from_pdb(str(dest));secondary=Dssp(pose).get_dssp_secstruct();helices=[];i=0
 for key,g in itertools.groupby(secondary):
  n=len(list(g))
  if key=='H' and n>=8:helices.append([i+1,i+n])
  i+=n
 tm={}
 for name,ref in refs.items():
  t=TMalign();assert t.apply(pose,ref)==0
  tm[name]={'normalized_new_length':float(t.TMscore(pose.total_residue())),'normalized_control_length':float(t.TMscore(ref.total_residue()))}
 rec={**j,'sha256':digest,'DSSP':secondary,'helices_min8':helices,'TM_vs_locked':tm,'strict_low_TM_fold_diversity':all(max(x.values())<.5 for x in tm.values())}
 if j['id'] in generated:
  ref=pyrosetta.pose_from_pdb(generated[j['id']]);t=TMalign();assert t.apply(pose,ref)==0
  rec['TM_to_generated_backbone']=float(t.TMscore(pose.total_residue()))
 records.append(rec);out.write_text(json.dumps(records,indent=2))
 print(j['id'],j['engine'],j['replicate'],helices,rec.get('TM_to_generated_backbone'),flush=True)
