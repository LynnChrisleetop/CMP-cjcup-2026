from pathlib import Path
import json,datetime,traceback
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from colabdesign.mpnn import mk_mpnn_model
from colabdesign.af.alphafold.common import residue_constants
r=Path(__file__).resolve().parent
def state(s,**kw):(r/'design-status.json').write_text(json.dumps({'stage':s,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 parent=json.loads((r/'controls.json').read_text())['d20_v11_07']
 diag=json.loads((r/'interface-diagnosis.json').read_text());mutable=diag['mutable_positions']
 fixed=','.join(['A','B','C']+['D'+str(i) for i in range(1,81) if i not in mutable])
 chosen=[x for x in diag['backbones'] if x['tag'] in ['AF2_model_1','OF3_seed42','OF3_seed43']]
 aa=residue_constants.restype_order
 model=mk_mpnn_model(model_name='v_48_020',weights='soluble',backbone_noise=0.0,seed=218812)
 all_logits=[];raw=[]
 for source in chosen:
  state('scoring_backbone',backbone=source['tag'])
  st=PDBParser(QUIET=True).get_structure('s',source['file'])[0]
  chains=[''.join(seq1(res.resname) for res in st[ch]) for ch in 'ABCD']
  assert chains[-1]==parent and [len(s) for s in chains]==[180,180,180,80]
  model.prep_inputs(pdb_filename=source['file'],chain='A,B,C,D',fix_pos=fixed,rm_aa='C,P,G,M')
  assert model._lengths==[180,180,180,80]
  logits=[]
  for seed in [218812,218813,218814]:
   model.set_seed(seed);out=model.score(seq=''.join(chains));a=np.asarray(out['logits'])
   assert a.shape[0]==620 and a.shape[1]>=20,a.shape
   logits.append(a[:,:20])
  all_logits.append(np.mean(logits,axis=0))
  raw.append({'backbone':source['tag'],'parent_score':float(np.asarray(out['score']).reshape(-1)[0])})
 np.savez_compressed(r/'parent-conditional-logits.npz',logits=np.stack(all_logits),backbones=np.array([x['tag'] for x in chosen]))
 options=[]
 for pos in mutable:
  for residue in 'ARNDQEHKILSF TWYV'.replace(' ',''):
   if residue==parent[pos-1]:continue
   deltas=[float(x[540+pos-1,aa[residue]]-x[540+pos-1,aa[parent[pos-1]]]) for x in all_logits]
   options.append({'position':pos,'from':parent[pos-1],'to':residue,'mutation':parent[pos-1]+str(pos)+residue,'delta_logit_by_backbone':deltas,'mean_delta_logit':float(np.mean(deltas)),'worst_delta_logit':min(deltas)})
 options.sort(key=lambda x:(x['worst_delta_logit'],x['mean_delta_logit']),reverse=True)
 (r/'single-site-proposals.json').write_text(json.dumps(options,indent=2))
 selected=[];positions=set()
 eligible=[x for x in options if x['mean_delta_logit']>0 and x['worst_delta_logit']>-.5]
 for item in eligible:
  if item['position'] in positions:continue
  positions.add(item['position']);selected.append(item)
  if len(selected)==4:break
 assert len(selected)>=2,selected
 candidates=[]
 def add(items):
  seq=list(parent)
  for x in items:seq[x['position']-1]=x['to']
  seq=''.join(seq);assert seq[51:]==parent[51:] and seq[22:29]==parent[22:29]
  candidates.append({'id':'d20_v12_'+str(len(candidates)+1).zfill(2),'parent':'d20_v11_07','sequence':seq,'mutations':[x['mutation'] for x in items],'proposal_evidence':items})
 for item in selected:add([item])
 if len(selected)>=2:add(selected[:2])
 if len(selected)>=3:add([selected[0],selected[2]])
 # Teacher-forced fixed-seed score all candidates on all three backbones.
 for source in chosen:
  model.prep_inputs(pdb_filename=source['file'],chain='A,B,C,D',fix_pos=fixed,rm_aa='C,P,G,M')
  st=PDBParser(QUIET=True).get_structure('s',source['file'])[0]
  target=''.join(seq1(res.resname) for ch in 'ABC' for res in st[ch])
  model.set_seed(218812);baseline=float(np.asarray(model.score(seq=target+parent)['score']).reshape(-1)[0])
  for candidate in candidates:
   model.set_seed(218812);score=float(np.asarray(model.score(seq=target+candidate['sequence'])['score']).reshape(-1)[0])
   candidate.setdefault('mpnn_scores',{})[source['tag']]={'parent':baseline,'candidate':score,'delta_candidate_minus_parent':score-baseline}
 (r/'selection.json').write_text(json.dumps(candidates,indent=2))
 (r/'design-audit.json').write_text(json.dumps({'backbones':chosen,'mutable':mutable,'fixed_positions':fixed,'parent':parent,'seeds':[218812,218813,218814],'max_mutations':2,'target_unchanged':True,'loops_and_52_80_unchanged':True,'scores_are_not_affinity':True},indent=2))
 (r/'candidates.fasta').write_text(''.join('>'+x['id']+' '+','.join(x['mutations'])+'\n'+x['sequence']+'\n' for x in candidates))
 state('complete',candidates=len(candidates));print(json.dumps(candidates,indent=2),flush=True)
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise
