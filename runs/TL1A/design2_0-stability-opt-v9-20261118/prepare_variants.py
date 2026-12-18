from pathlib import Path
import json,datetime,traceback
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from colabdesign.mpnn import mk_mpnn_model
from colabdesign.af.alphafold.common import residue_constants
r=Path(__file__).resolve().parent
def state(s,**kw):(r/'status.json').write_text(json.dumps({'stage':s,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 state('designing_sequences',rationale='AF2 standard-MSA low confidence in second loop and third helix; preserve all interface residues')
 parent=(r/'parent-sequence.txt').read_text().strip()
 st=PDBParser(QUIET=True).get_structure('s',r/'source.pdb')[0]
 seqs={ch:''.join(seq1(x.resname) for x in st[ch]) for ch in 'ABCD'}
 assert seqs['D']==parent and len(parent)==80
 target=np.array([a.coord for ch in 'ABC' for a in st[ch].get_atoms() if a.element!='H'])
 mutable=list(range(52,81))
 for pos,res in enumerate(st['D'],1):
  if pos not in mutable:continue
  atoms=np.array([a.coord for a in res if a.element!='H'])
  assert np.linalg.norm(atoms[:,None]-target[None,:],axis=-1).min()>5.0,(pos,'interface cannot be mutated')
 fixed=','.join(['A','B','C']+['D'+str(i) for i in range(1,81) if i not in mutable])
 model=mk_mpnn_model(model_name='v_48_020',weights='soluble',backbone_noise=0.0,seed=218909)
 model.prep_inputs(pdb_filename=str(r/'source.pdb'),chain='A,B,C,D',fix_pos=fixed,rm_aa='C')
 assert model._lengths==[164,164,164,80]
 variants={};raw=[]
 aa=residue_constants.restype_order;target_seq=''.join(seqs[x] for x in 'ABC')
 for temp in [0.1,0.2]:
  out=model.sample(temperature=temp,num=1,batch=4)
  for i,full in enumerate(out['seq']):
   parts=str(full).split('/');assert parts[:3]==[seqs[x] for x in 'ABC']
   proposed=parts[-1];assert all(proposed[j-1]==parent[j-1] for j in range(1,81) if j not in mutable)
   changes=[j for j in mutable if proposed[j-1]!=parent[j-1]]
   logits=out['logits'][i]
   changes=sorted(changes,key=lambda j:float(logits[492+j-1,aa[proposed[j-1]]]-logits[492+j-1,aa[parent[j-1]]]),reverse=True)[:4]
   sequence=list(parent)
   for j in changes:sequence[j-1]=proposed[j-1]
   sequence=''.join(sequence)
   raw.append({'temperature':temp,'proposed_sequence':proposed,'retained_changes':changes})
   if sequence==parent or sequence in variants:continue
   model.set_seed(218909)
   score=float(np.asarray(model.score(seq=target_seq+sequence)['score']).reshape(-1)[0])
   variants[sequence]={'sequence':sequence,'mpnn_mutable_region_score':score,'mutations':[parent[j-1]+str(j)+sequence[j-1] for j in sorted(changes)],'temperature':temp}
 ranked=sorted(variants.values(),key=lambda x:x['mpnn_mutable_region_score'])
 selected=ranked[:2]
 for i,x in enumerate(selected):x['id']='d20_v9_'+str(i+1).zfill(2)
 model.set_seed(218909);parent_score=float(np.asarray(model.score(seq=target_seq+parent)['score']).reshape(-1)[0])
 (r/'selection.json').write_text(json.dumps(selected,indent=2))
 (r/'all-variants.json').write_text(json.dumps(ranked,indent=2))
 (r/'design-audit.json').write_text(json.dumps({'mutable_noninterface_positions':mutable,'fixed_positions':fixed,'max_mutations':4,'parent_mpnn_mutable_region_score':parent_score,'raw_samples':raw,'target_sequences_fixed':True,'binder_positions_1_to_51_fixed':True,'score_is_not_affinity':True},indent=2))
 assert len(selected)>0
 state('sequences_ready',variants=len(selected),mutable_positions=mutable)
 print(json.dumps(selected),flush=True)
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise
