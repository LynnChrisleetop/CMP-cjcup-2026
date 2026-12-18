from pathlib import Path
import json
from Bio.PDB import MMCIFParser,PDBIO
from colabdesign.mpnn import mk_mpnn_model
r=Path(__file__).resolve().parent
source=json.loads((r/'source.json').read_text())
pilot=r.parent/'boltzgen-v6-pilot-20261118'
st=MMCIFParser(QUIET=True).get_structure('generated',str(pilot/source['file']))
io=PDBIO();io.set_structure(st);io.save(str(r/'source.pdb'))
n=source['binder_length'];original=source['binder_sequence']
cys=[i+1 for i,a in enumerate(original) if a=='C']
fixed=','.join(['B','C','D']+['A'+str(i) for i in cys])
model=mk_mpnn_model(model_name='v_48_020',weights='soluble',backbone_noise=0.0,seed=218000+n)
model.prep_inputs(pdb_filename=str(r/'source.pdb'),chain='B,C,D,A',fix_pos=fixed,rm_aa='C')
assert model._lengths==[164,164,164,n],model._lengths
target=(r.parent/'of3-v6-crosscheck-20261118/target.fasta').read_text().splitlines()[1]
items=[{'id':'native_generation_'+str(n),'sequence':original,'method':'BoltzGen raw generated sequence','source':source['file']}]
for temp in [0.1,0.2]:
 out=model.sample(temperature=temp,num=1,batch=2)
 for i,full in enumerate(out['seq']):
  parts=str(full).split('/');assert parts[:3]==[target]*3
  seq=parts[3];assert len(seq)==n and all(seq[j-1]=='C' for j in cys)
  if any(x['sequence']==seq for x in items):continue
  items.append({'id':'soluble_mpnn_'+str(n)+'_t'+str(temp).replace('.','')+'_'+str(i),'sequence':seq,'method':'SolubleMPNN','temperature':temp,'mpnn_score':float(out['score'][i]),'fixed_binder_cysteines':cys,'target_fixed':True,'source':source['file']})
(r/'queue.json').write_text(json.dumps(items,indent=2))
(r/'sequence-design-settings.json').write_text(json.dumps({'model':'v_48_020','weights':'soluble','seed':218000+n,'fixed_positions':fixed,'omit_new_cysteine':True,'samples_per_temperature':2},indent=2))
print('SEQUENCES_PREPARED',len(items),flush=True)
