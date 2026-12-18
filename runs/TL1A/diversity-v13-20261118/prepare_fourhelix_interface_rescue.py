from pathlib import Path
import os,json,traceback,datetime
os.environ['CUDA_VISIBLE_DEVICES']='';os.environ['JAX_PLATFORMS']='cpu'
os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:8]))
import numpy as np
from Bio.PDB import PDBParser,PDBIO
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.SeqUtils import seq1
from colabdesign.mpnn import mk_mpnn_model
from colabdesign.af.alphafold.common import residue_constants
r=Path(__file__).resolve().parent;out=r/'fourhelix-interface-rescue';out.mkdir(exist_ok=True)
def state(stage,**kw):(out/'status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 sid='fhl96_design_1_0';parent=json.loads((r.parent/'af2-diversity-v13-20261118/sequences.json').read_text())[sid]
 gen=next(x for x in json.loads((r/'generated-review.json').read_text()) if x['id']==sid and x['stage']=='intermediate_designs_inverse_folded')
 parser=PDBParser(QUIET=True)
 orig=parser.get_structure('af',r.parent/'af2-diversity-v13-20261118'/sid/'model_1.pdb')[0]
 st=Structure('canonical');model=Model(0);st.add(model)
 for old,new in zip('BCDE','ABCD'):
  chain=Chain(new);model.add(chain)
  for i,rr in enumerate(orig[old],1):
   cp=rr.copy();cp.id=(' ',i,' ');chain.add(cp)
 io=PDBIO();io.set_structure(st);af=out/'AF2_model1.pdb';io.save(str(af))
 sources=[('generated',Path(gen['complex_pdb'])),('AF2_model1',af)]
 masks=[];data=[]
 secondary=next(x['DSSP'] for x in json.loads((r/'generated-structure-review.json').read_text())['records'] if x['id']==sid and x['stage']=='intermediate_designs_inverse_folded')
 for name,p in sources:
  m=parser.get_structure(name,p)[0];seqs=[''.join(seq1(rr.resname) for rr in m[c]) for c in 'ABCD'];assert seqs[-1]==parent
  tx=np.array([a.coord for c in 'ABC' for a in m[c].get_atoms() if a.element!='H'])
  pos={i for i,res in enumerate(m['D'],1) if secondary[i-1]=='H' and np.linalg.norm(tx-res['CA'].coord,axis=1).min()<8}
  masks.append(pos);data.append((name,p,seqs))
 mutable=sorted(set.intersection(*masks));assert mutable and len(mutable)<len(parent)
 fixed=','.join(['A','B','C']+['D'+str(i) for i in range(1,len(parent)+1) if i not in mutable])
 mpnn=mk_mpnn_model(model_name='v_48_020',weights='soluble',backbone_noise=0,seed=218914)
 aa=residue_constants.restype_order;logits=[]
 for name,p,seqs in data:
  state('scoring',backbone=name)
  mpnn.prep_inputs(pdb_filename=str(p),chain='A,B,C,D',fix_pos=fixed,rm_aa='C,P,G,M')
  assert mpnn._lengths==list(map(len,seqs))
  offset=sum(map(len,seqs[:3]));ls=[]
  for seed in [218914,218915,218916]:
   mpnn.set_seed(seed);s=mpnn.score(seq=''.join(seqs));ls.append(np.asarray(s['logits'])[offset:offset+len(parent),:20])
  logits.append(np.mean(ls,axis=0))
 proposals=[]
 for pos in mutable:
  for a in 'ARNDQEHKILSTFWYV':
   if a==parent[pos-1]:continue
   deltas=[float(x[pos-1,aa[a]]-x[pos-1,aa[parent[pos-1]]]) for x in logits]
   proposals.append({'position':pos,'from':parent[pos-1],'to':a,'mutation':parent[pos-1]+str(pos)+a,'delta_by_backbone':deltas,'worst_delta':min(deltas),'mean_delta':float(np.mean(deltas))})
 proposals.sort(key=lambda x:(x['worst_delta'],x['mean_delta']),reverse=True)
 (out/'all-proposals.json').write_text(json.dumps(proposals,indent=2))
 eligible=[x for x in proposals if x['worst_delta']>0]
 selected=[]
 if eligible:
  best=eligible[0];seq=parent[:best['position']-1]+best['to']+parent[best['position']:]
  selected=[{'id':'fhl96_interface_01','sequence':seq,'source_backbone':sid,'parent_sequence':parent,'mutation':best,'reference_complex_pdb':gen['complex_pdb'],'reference_binder_pdb':gen['binder_pdb'],'arm':'fourhelix96_loops','reference_scope':'Native parent backbone; proposed sequence requires independent validation.'}]
 (out/'selection.json').write_text(json.dumps(selected,indent=2))
 (out/'audit.json').write_text(json.dumps({'sources':[{'name':x[0],'file':str(x[1]),'target_lengths':list(map(len,x[2][:3]))} for x in data],'mutable_positions':mutable,'criterion':'Helical positions with CA within8 A of target heavy atoms in BOTH generated and AF2 model1 poses; only single substitution with positive logit delta on both backbones. OF3 and AF2 model3 are independent checks, not used in proposal.','seeds':[218914,218915,218916],'score_is_not_affinity':True,'locked_V12_family_unchanged':True},indent=2))
 state('complete',selected=len(selected),mutable=len(mutable));print(json.dumps(selected,indent=2))
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise
