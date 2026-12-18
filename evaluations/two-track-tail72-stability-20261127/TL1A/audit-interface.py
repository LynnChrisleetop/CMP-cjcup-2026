from pathlib import Path
import csv,json,math,sys
import numpy as np
from Bio.PDB import PPBuilder
from Bio.PDB.vectors import calc_dihedral
from scipy.spatial.distance import cdist

w=Path(__file__).resolve().parent
ev=w.parents[1]
sys.path.insert(0,str(ev/'two-track-surface-direction-20261126'))
import common as c
identifier='tl_dualmotif69_2_variant1_tail72'
archive=ev/'two-track-calibration-expansion-20261127/TL1A'
paired=ev/'two-track-paired-codesign-20261126/TL1A/history/inference'
src={112:archive/'archive-complex/inference/seed112'/identifier,119:archive/'tail72-fresh-diagnostic/inference/seed119'/identifier}
for seed in (80,82,84,85):src[seed]=paired/f'seed{seed}'/identifier
assert all((x/'model.pdb').is_file() for x in src.values())
def heavy(obj):return [a for a in obj.get_atoms() if a.element not in ('H','D')]
def dihedral(residues,position,names):
    xyz=[residues[i][a].get_vector() for i,a in names]
    return math.degrees(calc_dihedral(*xyz))
def coord(x):return np.array([a.coord for a in x])
def describe(a):return (a.parent.parent.id,a.parent.id[1],a.parent.resname,a.name)
base=c.load_model(src[112]/'model.pdb')
coords=lambda m:{x.id:c.geometry.ca(x) for x in m}
out={}
for seed,path in src.items():
    model=c.load_model(path/'model.pdb')
    pose=c.design_pose(coords(base),coords(model),'TL1A')
    phys=dict(zip('ABC',pose['chain_map']))
    same=next(k for k in 'ABC' if phys[k]=='A')
    residues=model['D']
    receptor=[a for k in 'ABC' for a in heavy(model[k])]
    records={}
    for i in range(51,58):
        r=residues[i]
        atoms=heavy(r)
        x=cdist(coord(atoms),coord(receptor))
        pairs=[dict(binder=describe(atoms[j]),target=describe(receptor[k]),mapped_chain=phys[receptor[k].parent.parent.id],
                    distance_A=float(x[j,k])) for j,k in zip(*(x<4.5).nonzero())]
        local=[a for s in residues if abs(s.id[1]-i)>1 for a in heavy(s)]
        by_atom={}
        for atom in atoms:
            if atom.name in ('N','CA','C','O'):continue
            d=cdist([atom.coord],coord(local))[0]
            order=np.argsort(d)[:4]
            t=np.argsort(x[atoms.index(atom)])[:4]
            by_atom[atom.name]=dict(binder_near=[(describe(local[j]),float(d[j])) for j in order],
                                     target_near=[(describe(receptor[j]),float(x[atoms.index(atom),j])) for j in t])
        phi=dihedral(residues,i,[(i-1,'C'),(i,'N'),(i,'CA'),(i,'C')])
        psi=dihedral(residues,i,[(i,'N'),(i,'CA'),(i,'C'),(i+1,'N')])
        records[i]=dict(aa=r.resname,phi=phi,psi=psi,target_contacts=sorted(pairs,key=lambda q:q['distance_A']),contacts_by_atom=by_atom)
    pae=np.load(path/'confidence-native.npz')['pae_angstrom']
    target_pos='ABC'.index(same)*180+116
    row=dict(source=str(path.relative_to(c.project)),mapped_focus_chain=same,
             pose_to_seed112={k:v for k,v in pose.items() if k!='all_maps'},
             Lys54_CB_Tyr117_OH_A=float(np.linalg.norm(residues[54]['CB'].coord-model[same][117]['OH'].coord)),
             Lys54_CA_Tyr117_CA_A=float(np.linalg.norm(residues[54]['CA'].coord-model[same][117]['CA'].coord)),
             Lys54_Tyr117_PAE_A=[float(pae[540+53,target_pos]),float(pae[target_pos,540+53])],
             local=records)
    out[seed]=row
    k=records[54]; nz=k['contacts_by_atom']['NZ']
    print(seed, same, round(row['Lys54_CB_Tyr117_OH_A'],3),tuple(round(k[p],1) for p in ('phi','psi')), nz['target_near'][0],nz['binder_near'][0],flush=True)
c.dump(w/'interface-audit.json',out)
