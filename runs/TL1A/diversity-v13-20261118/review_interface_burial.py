from pathlib import Path
import json,hashlib
import numpy as np
from Bio.PDB import PDBParser,ShrakeRupley
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
r=Path(__file__).resolve().parent
parser=PDBParser(QUIET=True)
def isolated(chains):
 s=Structure('isolated');m=Model(0);s.add(m)
 for c in chains:m.add(c.copy())
 return s
jobs=[]
for e in json.loads((r/'ipsae/source-index.json').read_text()):
 if e['id']=='d20_v12_02' and ((e['engine']=='AF2' and e['replicate']=='model_1') or (e['engine']=='OF3' and e['replicate']=='seed42')):
  jobs.append({'id':e['id'],'stage':e['engine']+'_'+e['replicate'],'file':str(Path(e['folder'])/'model.pdb'),'binder':e['binder']})
 elif not e.get('reused_frozen_control') and e['replicate'] in ['model_1','seed42']:
  jobs.append({'id':e['id'],'stage':e['engine']+'_'+e['replicate'],'file':str(Path(e['folder'])/'model.pdb'),'binder':e['binder']})
for x in json.loads((r/'generated-review.json').read_text()):
 if x['stage']=='intermediate_designs' and x['arm'] in ['alternate80','fourhelix96_loops']:
  jobs.append({'id':x['id'],'stage':'generated_raw_fullatom','file':x['complex_pdb'],'binder':'D'})
outpath=r/'interface-burial-review.json'
rows=json.loads(outpath.read_text())['records'] if outpath.exists() else []
hydro={'ALA','VAL','ILE','LEU','MET','PHE','TRP','TYR'}
for job in jobs:
 digest=hashlib.sha256(Path(job['file']).read_bytes()).hexdigest()
 if any(x['source_sha256']==digest and x['id']==job['id'] and x['stage']==job['stage'] for x in rows):continue
 model=parser.get_structure('complex',job['file'])[0];bc=job['binder']
 bound=isolated(list(model));target=isolated([c for c in model if c.id!=bc]);binder=isolated([model[bc]])
 sr=ShrakeRupley(n_points=200,probe_radius=1.4)
 for obj in [bound,target,binder]:sr.compute(obj,level='A')
 free={}
 for obj in [target,binder]:
  for c in obj[0]:
   for rr in c:
    for atom in rr:free[(c.id,rr.id,atom.name)]=atom.sasa
 totals={'binder':0.,'target':0.};hydrophobic={'binder':0.,'target':0.};buried_res=[]
 for c in bound[0]:
  role='binder' if c.id==bc else 'target'
  for rr in c:
   delta=sum(max(0.,free[(c.id,rr.id,a.name)]-a.sasa) for a in rr)
   totals[role]+=delta
   if rr.resname in hydro:hydrophobic[role]+=delta
   if delta>5:buried_res.append({'chain':c.id,'position':rr.id[1],'residue':rr.resname,'buried_A2':delta})
 rec={**job,'source_sha256':digest,'delta_SASA_A2':totals,'buried_interface_area_half_sum_A2':sum(totals.values())/2,'hydrophobic_residue_buried_SASA_A2':hydrophobic,'buried_residues_over5A2':buried_res}
 rows.append(rec)
 outpath.write_text(json.dumps({'method':'Bio.PDB ShrakeRupley 200 sphere points probe1.4 A; isolated trimer plus isolated binder versus complex. Delta SASA reported per partner and half-sum; generated raw sequences differ from IFold and are geometry diagnostics only. No experimental affinity inference.','records':rows},indent=2))
 print(job['id'],job['stage'],round(rec['buried_interface_area_half_sum_A2'],1),flush=True)
