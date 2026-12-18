
from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True)
selected=json.loads((r/'fold-screen-selection.json').read_text());fold=json.loads((r/'fold-screen/results.json').read_text());parents={x['backbone_id']:x for x in json.loads((r.parent/'core-beta-remodel-v19-20261120/parents-v2.json').read_text())}
def fit(a,b):
 am=a.mean(0);bm=b.mean(0);u,_,v=np.linalg.svd((a-am).T@(b-bm));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v;return rot,bm-am@rot
def rms(a,b):return float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1))))
rows=[]
for x in selected:
 v19=next(z for z in json.loads((r.parent/'core-beta-remodel-v19-20261120/selected-complex.json').read_text()) if z['backbone_id']==x['parent_backbone']);p=parents[v19['parent_backbone']];core=np.array(x['fixed_positions'])-1;mobile=np.array(x['remodel_positions'])-1
 ref=np.array([z['CA'].coord for z in parser.get_structure('r',x['backbone'])[0]['D']])
 for fr in [z for z in fold if z['id']==x['id']]:
  pred=parser.get_structure('p',r/'fold-screen'/x['id']/(fr['model']+'.pdb'))[0]
  xyz=np.array([z['CA'].coord for ch in pred for z in ch]);rot,t=fit(xyz[core],ref[core])
  fixedbeta=[i-1 for i in x['fixed_positions'] if p['secondary_structure'][i-1]=='E']
  rows.append({'id':x['id'],'model':fr['model'],'fixed_core_CA_RMSD_A':rms((xyz@rot+t)[core],ref[core]),'mobile_CA_RMSD_after_core_fit_A':rms((xyz@rot+t)[mobile],ref[mobile]),'fixed_beta_positions':len(fixedbeta),'fixed_beta_positions_predicted_beta':sum(fr['secondary_structure'][i]=='E' for i in fixedbeta)})
(r/'fold-core-audit.json').write_text(json.dumps(rows,indent=2))
chosen={x['id'] for x in json.loads((r/'selected-complex.json').read_text())}
print(json.dumps([x for x in rows if x['id'] in chosen],indent=2))
