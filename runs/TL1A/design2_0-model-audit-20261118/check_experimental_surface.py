from pathlib import Path
import json,numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent;p=r.parents[2]
v=r.parent/'of3-boltzgen-v7-validation-20261118'
m=json.loads((v/'bg7_design_2_0.manifest.json').read_text());d=MMCIF2Dict(str(Path(m['output_dir'])/m['samples'][0]['structure']))
xyz=np.array([[float(d['_atom_site.Cartn_'+a][i]) for a in 'xyz'] for i in range(len(d['_atom_site.label_atom_id']))])
chain=d['_atom_site.label_asym_id'];names=d['_atom_site.label_atom_id'];resi=np.array(d['_atom_site.label_seq_id'],int)
ref=PDBParser(QUIET=True).get_structure('t',p/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb')[0]
cas={ch:np.array([res['CA'].coord for res in ref[ch] if 'CA' in res]) for ch in 'ABC'}
review=json.loads((v/'priority-geometry-review.json').read_text())
row=next(x for x in review if x.get('sequence_id')=='bg7_design_2_0' and x.get('seed')==42)
ep=sorted(set((a,b) for a,b,c in row['contact_residue_pairs']))
a=np.array([xyz[next(i for i,n in enumerate(names) if n=='CA' and chain[i]==ch and resi[i]==idx)] for ch,idx in ep])
b=np.array([cas[ch][idx-1] for ch,idx in ep])
ac=a.mean(0);bc=b.mean(0);u,_,vt=np.linalg.svd((a-ac).T@(b-bc));q=np.eye(3);q[-1,-1]=np.linalg.det(u@vt);rot=u@q@vt;shift=bc-ac@rot
bi=[i for i,c in enumerate(chain) if c=='D' and d['_atom_site.type_symbol'][i]!='H']
binder=xyz[bi]@rot+shift
target=np.array([atom.coord for atom in ref.get_atoms() if atom.element!='H'])
dist=np.linalg.norm(target[:,None]-binder[None,:],axis=-1)
result={'interface_target_CA_count':len(ep),'interface_target_CA_RMSD_OF3_to_2RE9_A':float(np.sqrt(np.mean(np.sum(((a-ac)@rot-(b-bc))**2,axis=1)))),'transferred_binder_min_heavy_atom_distance_A':float(dist.min()),'transferred_interface_pairs_under1_5A':int((dist<1.5).sum()),'transferred_interface_pairs_under4_5A':int((dist<4.5).sum()),'note':'Diagnostic local-epitope alignment; transferred pose is not an independent prediction or accepted model.'}
atoms=list(atom for atom in ref.get_atoms() if atom.element!='H')
pairs=np.argwhere(dist<1.5)
result['clashing_atom_pairs']=[{'target_chain':atoms[i].get_parent().get_parent().id,'target_residue_author':atoms[i].get_parent().id[1],'target_atom':atoms[i].name,'binder_residue':int(resi[bi[j]]),'binder_atom':names[bi[j]],'distance_A':float(dist[i,j])} for i,j in pairs]
lines=[];serial=1
for atom in ref.get_atoms():
 if atom.element=='H':continue
 residue=atom.get_parent();ch=residue.get_parent().id;x,y,z=atom.coord
 lines.append(f"ATOM  {serial:5d} {atom.name:>4s} {residue.resname:3s} {ch}{residue.id[1]:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{atom.bfactor:6.2f}          {atom.element:>2s}\n");serial+=1
for j,i in enumerate(bi):
 x,y,z=binder[j];element=d['_atom_site.type_symbol'][i];resname=d['_atom_site.label_comp_id'][i]
 lines.append(f"ATOM  {serial:5d} {names[i]:>4s} {resname:3s} D{resi[i]:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {element:>2s}\n");serial+=1
(r/'experimental_target_transferred_binder.pdb').write_text(''.join(lines)+'END\n')
(r/'experimental-surface-comparison.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
