from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True)
gen=next(x for x in json.loads((r/'generated-review.json').read_text()) if x['id']=='alt80_design_3_0' and x['stage']=='intermediate_designs_inverse_folded')
m=parser.get_structure('g',gen['binder_pdb'])[0];ref=np.array([x['CA'].coord for c in m for x in c if 'CA' in x]);monomers=[];selfs=[]
for sid in ['alt80_design_3_0','alt80_mpnn_3_0_t0_s1']:
 d=r/'monomer-validation'/sid
 if (d/'results.json').exists():
  for x in json.loads((d/'results.json').read_text()):
   m=parser.get_structure('m',d/(x['model']+'.pdb'))[0];xyz=np.array([z['CA'].coord for c in m for z in c if 'CA' in z]);assert len(xyz)==len(ref)==80
   a=xyz-xyz.mean(0);b=ref-ref.mean(0);u,_,v=np.linalg.svd(a.T@b);q=np.eye(3);q[-1,-1]=np.linalg.det(u@v)
   rmsd=float(np.sqrt(np.mean(np.sum((a@u@q@v-b)**2,axis=1))))
   monomers.append({**x,'CA_RMSD_to_generated_backbone_A':rmsd,'scope':'Single-query independent monomer fold; not Tm or measured stability.'})
 d=r/('self-association-of3' if sid=='alt80_design_3_0' else 'self-association-mpnn-of3')
 mf=d/(sid+'.manifest.json')
 if mf.exists():
  man=json.loads(mf.read_text());root=Path(man['output_dir'])
  for s in man['samples']:
   x=json.loads((root/s['summary']).read_text());selfs.append({'id':sid,'seed':s['seed'],'iptm':x['iptm'],'avg_plddt':x['avg_plddt'],'scope':'Identical-sequence dimer prediction; not experimental monomericity or aggregation assay.'})
(r/'monomer-review.json').write_text(json.dumps(monomers,indent=2));(r/'self-association-review.json').write_text(json.dumps(selfs,indent=2))
print('monomers',len(monomers),'self association',len(selfs))
