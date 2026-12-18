
from pathlib import Path
import json,copy
from Bio.PDB import PDBParser,PDBIO,Structure,Model,Chain
from polar_utils import pyrosetta,sf,hbonds
r=Path(__file__).resolve().parent
ids=set(json.loads((r/'plan.json').read_text())['prediction_sequences'])
sources=[x for x in json.loads((r/'ipsae/source-index.json').read_text()) if x['id'] in ids]
out=r/'blind-polar-review';out.mkdir(exist_ok=True);rows=[]
for entry in sources:
 original=PDBParser(QUIET=True).get_structure('x',Path(entry['folder'])/'model.pdb')[0]
 chains=[c for c in original]
 targets=[c for c in chains if len(list(c.get_residues()))==180]
 binders=[c for c in chains if len(list(c.get_residues()))==80]
 assert len(targets)==3 and len(binders)==1
 st=Structure.Structure('x');mo=Model.Model(0);st.add(mo)
 for new,c in zip('ABCD',targets+binders):
  nc=Chain.Chain(new);mo.add(nc)
  for i,res in enumerate(c,1):
   rr=res.copy();rr.detach_parent();rr.id=(' ',i,' ');nc.add(rr)
 dest=out/(entry['id']+'_'+entry['engine']+'_'+entry['replicate']+'.pdb')
 io=PDBIO();io.set_structure(st);io.save(str(dest))
 p=pyrosetta.pose_from_pdb(str(dest));sf(p)
 perchain=[]
 for chain in 'ABC':
  sites=[{'chain':chain,'residue':150,'UniProt':221,'resname':'GLN','atom':'NE2','role':'donor'},
         {'chain':chain,'residue':151,'UniProt':222,'resname':'GLU','atom':'OE2','role':'acceptor'}]
  result=hbonds(p,sites)
  perchain.append({'target_chain':chain,**result})
 rows.append({'id':entry['id'],'engine':entry['engine'],'replicate':entry['replicate'],
              'no_repacking_or_minimization':True,'hydrogens_added_by_Rosetta':True,
              'max_requested_sites_same_target_chain':max(x['matched_requested_sites'] for x in perchain),
              'chains':perchain})
(r/'blind-polar-audit.json').write_text(json.dumps(rows,indent=2))
print([(x['engine'],x['replicate'],x['max_requested_sites_same_target_chain']) for x in rows])
