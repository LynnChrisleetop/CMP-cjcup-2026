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
r=Path(__file__).resolve().parent;out=r/'alt3-interface-consensus';out.mkdir(exist_ok=True)
def state(stage,**kw):(out/'status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 sid='alt80_design_3_0';parent=json.loads((r.parent/'af2-diversity-v13-20261118/sequences.json').read_text())[sid]
 gen=next(x for x in json.loads((r/'generated-review.json').read_text()) if x['id']==sid and x['stage']=='intermediate_designs_inverse_folded')
 index=json.loads((r/'ipsae/source-index.json').read_text())
 entries=[x for x in index if x['id']==sid and ((x['engine']=='AF2' and x['replicate']=='model_3') or (x['engine']=='OF3' and x['replicate'] in ['seed42','seed43']))]
 assert len(entries)==3
 parser=PDBParser(QUIET=True);data=[];contacts=[]
 secondary=next(x['DSSP'] for x in json.loads((r/'generated-structure-review.json').read_text())['records'] if x['id']==sid and x['stage']=='intermediate_designs_inverse_folded')
 for e in entries:
  name=e['engine']+'_'+e['replicate'];orig=parser.get_structure(name,str(Path(e['folder'])/'model.pdb'))[0]
  tc=[c.id for c in orig if c.id!=e['binder']];assert len(tc)==3
  st=Structure(name);model=Model(0);st.add(model)
  for old,new in zip(tc+[e['binder']],'ABCD'):
   chain=Chain(new);model.add(chain)
   for i,rr in enumerate(orig[old],1):
    cp=rr.copy();cp.id=(' ',i,' ');chain.add(cp)
  dest=out/(name+'.pdb');io=PDBIO();io.set_structure(st);io.save(str(dest))
  seqs=[''.join(seq1(rr.resname) for rr in model[c]) for c in 'ABCD'];assert [len(x) for x in seqs]==[180]*3+[80] and seqs[-1]==parent
  tx=np.array([a.coord for c in 'ABC' for a in model[c].get_atoms() if a.element!='H'])
  hit=set()
  for i,res in enumerate(model['D'],1):
   bx=np.array([a.coord for a in res if a.element!='H'])
   if secondary[i-1]=='H' and np.linalg.norm(bx[:,None]-tx[None,:],axis=-1).min()<5:hit.add(i)
  contacts.append(hit);data.append((name,dest,seqs))
 mutable=sorted(i for i in range(1,81) if sum(i in x for x in contacts)>=2)
 assert 1<len(mutable)<40,mutable
 fixed=','.join(['A','B','C']+['D'+str(i) for i in range(1,81) if i not in mutable])
 mpnn=mk_mpnn_model(model_name='v_48_020',weights='soluble',backbone_noise=0,seed=218915);aa=residue_constants.restype_order;logits=[]
 for name,p,seqs in data:
  state('scoring',backbone=name)
  mpnn.prep_inputs(pdb_filename=str(p),chain='A,B,C,D',fix_pos=fixed,rm_aa='C,P,G,M');assert mpnn._lengths==[180]*3+[80]
  ls=[]
  for seed in [218915,218916,218917]:
   mpnn.set_seed(seed);s=mpnn.score(seq=''.join(seqs));ls.append(np.asarray(s['logits'])[540:620,:20])
  logits.append(np.mean(ls,axis=0))
 proposals=[]
 for pos in mutable:
  for a in 'ARNDQEHKILSTFWYV':
   if a==parent[pos-1]:continue
   deltas=[float(x[pos-1,aa[a]]-x[pos-1,aa[parent[pos-1]]]) for x in logits]
   proposals.append({'position':pos,'from':parent[pos-1],'to':a,'mutation':parent[pos-1]+str(pos)+a,'delta_by_backbone':deltas,'worst_delta':min(deltas),'mean_delta':float(np.mean(deltas))})
 proposals.sort(key=lambda x:(x['worst_delta'],x['mean_delta']),reverse=True);(out/'all-proposals.json').write_text(json.dumps(proposals,indent=2))
 top=[];used=set()
 for x in proposals:
  if x['worst_delta']<=0 or x['position'] in used:continue
  top.append(x);used.add(x['position'])
  if len(top)==2:break
 selected=[]
 combos=[[x] for x in top]+([top] if len(top)==2 else [])
 for combo in combos:
  seq=list(parent)
  for x in combo:seq[x['position']-1]=x['to']
  seq=''.join(seq);assert all(seq[i-1]==parent[i-1] for i in range(1,81) if i not in mutable)
  selected.append({'id':'alt80_consensus_'+str(len(selected)+1).zfill(2),'sequence':seq,'source_backbone':sid,'parent_sequence':parent,'mutations':combo,'reference_complex_pdb':gen['complex_pdb'],'reference_binder_pdb':gen['binder_pdb'],'arm':'alternate80','reference_scope':'Original generated reference used for lineage/fold comparison only; actual validated pose shifted from requested epitope.'})
 for name,p,seqs in data:
  mpnn.prep_inputs(pdb_filename=str(p),chain='A,B,C,D',fix_pos=fixed,rm_aa='C,P,G,M')
  mpnn.set_seed(218915);baseline=float(np.asarray(mpnn.score(seq=''.join(seqs))['score']).reshape(-1)[0])
  for x in selected:
   mpnn.set_seed(218915);score=float(np.asarray(mpnn.score(seq=''.join(seqs[:3])+x['sequence'])['score']).reshape(-1)[0]);x.setdefault('teacher_forced_scores',{})[name]={'parent':baseline,'candidate':score}
 (out/'selection.json').write_text(json.dumps(selected,indent=2))
 (out/'audit.json').write_text(json.dumps({'sources':[{'name':x[0],'file':str(x[1])} for x in data],'mutable_positions':mutable,'contacts_by_source':[sorted(x) for x in contacts],'criterion':'Actual helical interface positions within5 A in at least two of three independent poses; positive mean conditional logit delta on EACH backbone; at most two changed positions; all non-interface and turn residues fixed.','important_limitation':'Sources have partially overlapping footprints but imperfect rigid-pose agreement. This is an ensemble proposal; confidence improvement and epitope identity must be tested independently.','seeds':[218915,218916,218917],'score_is_not_affinity':True,'locked_V12_family_unchanged':True},indent=2))
 state('complete',selected=len(selected),mutable=len(mutable));print(json.dumps(selected,indent=2))
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise
