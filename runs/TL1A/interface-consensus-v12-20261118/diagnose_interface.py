from pathlib import Path
import json,copy
import numpy as np
from Bio.PDB import PDBParser,PDBIO,Structure,Model,Chain
r=Path(__file__).resolve().parent;p=r.parents[2]
prev=p/'evaluations/TL1A/developability-novelty-v11-20261118'
sources=[x for x in json.loads((prev/'ipsae/source-index.json').read_text()) if x['id']=='d20_v11_07' and x['target_length']==180]
allrows=[];backbones=[]
for item in sources:
 source=Path(item['folder']);tag=item['engine']+'_'+item['replicate'];out=r/'backbones'/tag;out.mkdir(parents=True,exist_ok=True)
 old=PDBParser(QUIET=True).get_structure('s',source/'model.pdb')[0]
 st=Structure.Structure('s');m=Model.Model(0);st.add(m)
 for ch,chid in zip(old,'ABCD'):
  c=Chain.Chain(chid);m.add(c)
  for i,res in enumerate(ch,1):
   x=res.copy();x.detach_parent();x.id=(' ',i,' ');c.add(x)
 io=PDBIO();io.set_structure(st);io.save(str(out/'model.pdb'))
 targetres=[res for ch in 'ABC' for res in m[ch]];bind=list(m['D'])
 pae=np.array(json.loads((source/'confidence.json').read_text())['pae'])
 assert pae.shape==(620,620) and len(bind)==80
 for pos,res in enumerate(bind,1):
  xyz=np.array([a.coord for a in res if a.element!='H']);dist=[]
  for tr in targetres:
   txyz=np.array([a.coord for a in tr if a.element!='H'])
   dist.append(float(np.linalg.norm(xyz[:,None]-txyz[None,:],axis=-1).min()))
  contacts=np.where(np.array(dist)<5)[0]
  allrows.append({'position':pos,'engine':item['engine'],'replicate':item['replicate'],'min_heavy_distance_A':min(dist),'contact_residue_indices_0based':contacts.tolist(),'contact_PAE_mean_A':float(np.mean(np.r_[pae[540+pos-1,contacts],pae[contacts,540+pos-1]])) if len(contacts) else None})
 backbones.append({'tag':tag,'file':str(out/'model.pdb'),'source':item})
mutable=[pos for pos in range(3,52) if pos not in range(23,30) and sum(x['min_heavy_distance_A']<5 for x in allrows if x['position']==pos)>=3]
summary=[]
for pos in mutable:
 row={'position':pos,'contact_frequency':sum(x['min_heavy_distance_A']<5 for x in allrows if x['position']==pos)/4}
 for eng in ['AF2','OF3']:
  vals=[x['contact_PAE_mean_A'] for x in allrows if x['position']==pos and x['engine']==eng and x['contact_PAE_mean_A'] is not None]
  row[eng+'_contact_PAE_mean_A']=float(np.mean(vals)) if vals else None
 summary.append(row)
(r/'interface-diagnosis.json').write_text(json.dumps({'rows':allrows,'summary':summary,'mutable_positions':mutable,'backbones':backbones,'frozen':'positions1-2, first linker23-29, and all52-80 incl second linker and position57; only consensus contact-facing positions in1-51 mutable'},indent=2))
print(json.dumps(summary,indent=2));print('mutable',mutable)
