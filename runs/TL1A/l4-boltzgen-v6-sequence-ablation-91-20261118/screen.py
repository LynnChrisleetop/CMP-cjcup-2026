
from pathlib import Path
import json,os,time,math,datetime,traceback,hashlib
r=Path(__file__).resolve().parent
def state(stage,**kw):
 data={'stage':stage,'updated_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw}
 tmp=r/'status.tmp';tmp.write_text(json.dumps(data,indent=2));tmp.replace(r/'status.json')
def failures(metrics,model,filters):
 result=[]
 for display,key in [('pLDDT','plddt'),('pTM','ptm'),('i_pTM','i_ptm'),('pAE','pae'),('i_pAE','i_pae')]:
  name=f'{model+1}_{display}';rule=filters[name];threshold=rule['threshold'];value=float(metrics[key])
  if not math.isfinite(value) or threshold is not None and (value<threshold if rule['higher'] else value>threshold):result.append(name)
 return result
def tests():
 f=json.loads((r/'filters.json').read_text())
 m={'plddt':.8,'ptm':.55,'i_ptm':.5,'pae':.5,'i_pae':.35}
 assert failures(m,0,f)==[]
 for key,value in [('plddt',.79),('i_ptm',.49),('i_pae',.36),('ptm',float('nan'))]:
  bad=dict(m);bad[key]=value;assert failures(bad,0,f)
 (r/'filter-tests.json').write_text(json.dumps({'status':'PASS','cases':5},indent=2))
def main():
 tests();state('starting')
 import numpy as np
 from colabdesign import mk_afdesign_model
 base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
 project=base/'personal/DPcompetition/changjiang-cup-2026'
 target=project/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb'
 model=mk_afdesign_model(protocol='binder',num_recycles=3,data_dir=str(base/'root/.cache/changjiang-cup-2026/af2-params'),use_multimer=False,use_initial_guess=False,use_initial_atom_pos=False)
 model.prep_inputs(pdb_filename=str(target),chain='A,B,C',binder_len=91,rm_target_seq=False,rm_target_sc=False,seed=42)
 filters=json.loads((r/'filters.json').read_text());results=[]
 for item in json.loads((r/'queue.json').read_text()):
  state('running',sequence_id=item['id'],completed=len(results));record={'id':item['id'],'sequence':item['sequence'],'models':[],'AF2_prefilters_pass':True,'accepted_candidate':False}
  for mid in [0,1]:
   start=time.monotonic()
   model.predict(seq=item['sequence'],models=[mid],num_models=1,sample_models=False,num_recycles=3,dropout=False,seed=42,verbose=False)
   metrics={k:float(model.aux['log'][k]) for k in ['plddt','ptm','i_ptm','pae','i_pae']}
   fail=failures(metrics,mid,filters);stem=r/(item['id']+f'_model{mid+1}')
   model.save_pdb(str(stem)+'.pdb',get_best=False,aux=model.aux)
   np.savez_compressed(str(stem)+'.npz',pae_angstrom=np.asarray(model.aux['pae']),plddt_0_to_1=np.asarray(model.aux['plddt']))
   row={'model':mid+1,'metrics':metrics,'failed_filters':fail,'elapsed_seconds':time.monotonic()-start,'target_length':492,'binder_length':91,'pae_unit':'angstrom','plddt_scale':[0,1]}
   Path(str(stem)+'.json').write_text(json.dumps(row,indent=2));record['models'].append(row)
   print(json.dumps({'sequence':item['id'],**row}),flush=True)
   if fail:record['AF2_prefilters_pass']=False;break
  results.append(record)
  tmp=r/'results.tmp';tmp.write_text(json.dumps(results,indent=2));tmp.replace(r/'results.json')
 state('complete',sequences=len(results),AF2_prefilter_pass=sum(x['AF2_prefilters_pass'] for x in results),accepted_candidates=0,note='AF2 prefilter screen only; any pass still requires full geometry/Rosetta/novelty validation.')
if __name__=='__main__':
 import sys
 if '--check-only' in sys.argv:tests();print('Filter boundary tests PASS')
 else:
  try:main()
  except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise
