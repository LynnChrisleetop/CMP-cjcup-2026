from pathlib import Path
import os,json,datetime,traceback
os.environ['CUDA_VISIBLE_DEVICES']=''
os.environ['JAX_PLATFORM_NAME']='cpu'
os.environ['JAX_PLATFORMS']='cpu'
os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:8]))
os.environ.setdefault('OMP_NUM_THREADS','8')
import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from colabdesign.mpnn import mk_mpnn_model
r=Path(__file__).resolve().parent;out=r/'soluble-mpnn-reserve';out.mkdir(exist_ok=True)
def state(stage,**kw):(out/'status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 rows=json.loads((r/'generated-review.json').read_text())
 ss={(x['id'],x['stage']):x for x in json.loads((r/'generated-structure-review.json').read_text())['records']}
 chosen=[x for x in rows if x['stage']=='intermediate_designs_inverse_folded' and x['id'].endswith('_0') and x['geometry_triage_pass'] and (x['arm']=='fourhelix96_loops' or x['id'] in ['alt80_design_1_0','alt80_design_2_0','alt80_design_3_0'])]
 assert len(chosen)==7
 (out/'plan.json').write_text(json.dumps({'purpose':'Independent sequence redesign reserve on new backbones, not mutations of locked V12 family. Do not promote on MPNN score. Validate only after native IFold results guide selection.','backbones':[x['id'] for x in chosen],'target':'observed 164 aa trimer used only for generation; independent validation uses full180 target standard MSA','fixed':'all target residues and native inverse-folded residues outside actual DSSP H segments; preserve turns','model':'soluble v_48_020','temperatures':[.1,.2],'sequences_per_temperature':4,'seed':218913,'excluded_amino_acids':['C'],'hardware':'CPU; local GPUs reserved for AF2'},indent=2))
 model=mk_mpnn_model(model_name='v_48_020',weights='soluble',backbone_noise=0.0,seed=218913)
 allrows=[]
 target=(r.parent/'af2-diversity-v13-20261118/target.fasta').read_text().splitlines()[1][16:]
 for ix,item in enumerate(chosen):
  state('sampling',backbone=item['id'],completed=ix)
  d=out/item['id'];d.mkdir(exist_ok=True)
  if (d/'proposals.json').exists():
   allrows.extend(json.loads((d/'proposals.json').read_text()));continue
  secondary=ss[(item['id'],item['stage'])]['DSSP'];assert len(secondary)==item['binder_length']
  fixedloop=[i+1 for i,a in enumerate(secondary) if a!='H']
  fixed=','.join(['A','B','C']+['D'+str(i) for i in fixedloop])
  model.prep_inputs(pdb_filename=item['complex_pdb'],chain='A,B,C,D',fix_pos=fixed,rm_aa='C')
  assert model._lengths==[164,164,164,item['binder_length']]
  model.set_seed(218913+ix)
  baseline=float(np.asarray(model.score(seq=target*3+item['binder_sequence'])['score']).reshape(-1)[0])
  proposals=[]
  for j,temp in enumerate([.1,.2]):
   model.set_seed(218913+ix*10+j)
   sampled=model.sample(num=1,batch=4,temperature=temp,rescore=True)
   np.savez_compressed(d/('samples-'+str(temp)+'.npz'),**sampled)
   for k,full in enumerate(sampled['seq']):
    chains=str(full).split('/');assert chains[:3]==[target]*3
    seq=chains[-1];assert len(seq)==item['binder_length'] and 'C' not in seq
    assert all(seq[i-1]==item['binder_sequence'][i-1] for i in fixedloop)
    pa=ProteinAnalysis(seq)
    proposals.append({'id':item['id'].replace('_design_','_mpnn_')+'_t'+str(j)+'_s'+str(k),'source_backbone':item['id'],'arm':item['arm'],'sequence':seq,'native_IFold_sequence':item['binder_sequence'],'temperature':temp,'seed':218913+ix*10+j,'score':float(sampled['score'][k]),'native_IFold_score':baseline,'score_scope':'likelihood on fixed backbone; not affinity','fixed_turn_positions':fixedloop,'charge_pH7_4':pa.charge_at_pH(7.4),'GRAVY':pa.gravy(),'identity_to_native_IFold':sum(a==b for a,b in zip(seq,item['binder_sequence']))/len(seq)})
  (d/'proposals.json').write_text(json.dumps(proposals,indent=2));allrows.extend(proposals)
  (out/'proposals.json').write_text(json.dumps(allrows,indent=2))
 state('complete',backbones=len(chosen),proposals=len(allrows),qualified_candidates=None)
 print('complete',len(allrows),flush=True)
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise
