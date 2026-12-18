
from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
parents=json.loads((r/'parents.json').read_text());rows=[];selected=[]
for parent in parents:
 d=r/'docked'/parent['backbone_id'];assert json.loads((d/'status.json').read_text())['stage']=='complete'
 pool=[]
 for x in json.loads((d/'results.json').read_text()):
  if 'sequence' not in x:rows.append(x);continue
  seq=x['sequence'];a=ProteinAnalysis(seq);x.update(GRAVY=a.gravy(),pI=a.isoelectric_point(),Cys=seq.count('C'),NXS_NXT=any(seq[i]=='N' and seq[i+1]!='P' and seq[i+2] in 'ST' for i in range(78)))
  st=PDBParser(QUIET=True).get_structure('p',x['backbone'])[0]
  bx=np.array([a.coord for res in st['D'] for a in res if a.element not in ['H','D']])
  gly=[];loop=[]
  for ch in st:
   if ch.id=='D':continue
   rr=list(ch)
   for j,res in enumerate(rr):
    if j+88 in [133,229] and 'ND2' in res:gly.append(float(np.linalg.norm(bx-res['ND2'].coord,axis=1).min()))
    if 163<=j+88<=170:loop.append(res['CA'].coord)
  x['minimum_glycosite_ND2_A']=min(gly)
  x['minimum_uncertain_loop_CA_A']=float(cdist(bx,np.array(loop)).min())
  m=x['metrics'];b=x['parent_metrics'];reasons=[]
  if m['dG_REU']>=0:reasons.append('non-favorable Rosetta interface energy')
  if x['backbone_CA_displacement_A']>6:reasons.append('local pose moved >6 A')
  if m['dG_REU']>b['dG_REU']-3:reasons.append('interface energy improvement <3 REU')
  if m['total_interface_dSASA_A2']<b['total_interface_dSASA_A2']*1.05:reasons.append('burial improvement <5%')
  if m['shape_complementarity']<max(.5,b['shape_complementarity']-.02):reasons.append('shape complementarity insufficient')
  if m['delta_unsatisfied_Hbonds']>b['delta_unsatisfied_Hbonds']+2:reasons.append('increased unsatisfied polar groups')
  if x['GRAVY']>.5 or x['Cys'] or x['NXS_NXT']:reasons.append('sequence developability proxy')
  if min(gly)<8 or x['minimum_uncertain_loop_CA_A']<8:reasons.append('glycosite or uncertain loop proximity')
  if not x['mutated_positions']:reasons.append('no sequence change')
  x['interface_gate_pass']=not reasons;x['rejection_reasons']=reasons;rows.append(x)
  if not reasons:pool.append(x)
 pool.sort(key=lambda x:(x['metrics']['dG_REU'], -x['metrics']['shape_complementarity']))
 chosen=[]
 for x in pool:
  if all(sum(a!=b for a,b in zip(x['sequence'],y['sequence']))>=2 for y in chosen):chosen.append(x)
  if len(chosen)==2:break
 selected.extend(chosen)
(r/'interface-screen.json').write_text(json.dumps(rows,indent=2))
(r/'fold-screen-selection.json').write_text(json.dumps(selected,indent=2))
(r/'fold-screen.fasta').write_text(''.join('>'+x['id']+'\n'+x['sequence']+'\n' for x in selected))
print('designed',len(rows),'passed',sum(x.get('interface_gate_pass',False) for x in rows),'fold selected',len(selected),flush=True)
