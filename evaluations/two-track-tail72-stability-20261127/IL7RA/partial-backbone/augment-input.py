from pathlib import Path
import json,hashlib
import numpy as np
from Bio.PDB import PDBParser,MMCIFParser,PDBIO
from Bio.SeqUtils import seq1

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
root=Path.cwd()
first=json.load(open('input-preflight-before-cb.json'))
source=Path(first['native_design'])
donor=Path('../../../il7ra-independent-pilot-20261125/fold-only/il7_boltz_independent_design_1_0.cif').resolve()
m=PDBParser(QUIET=True).get_structure('input',source)[0]
design=list(m['D'])
s=''.join(seq1(x.resname) for x in design)
model=MMCIFParser(QUIET=True).get_structure('donor',donor)[0]
candidates=[list(c) for c in model if ''.join(seq1(x.resname) for x in c)==s]
assert len(candidates)==1
original_coords={a.full_id[2:]:a.coord.copy() for a in m.get_atoms()}
moves=[]
for n,(dest,src) in enumerate(zip(design,candidates[0]),1):
    if dest.resname=='GLY' or 'CB' in dest:continue
    assert 'CB' in src,(n,src.resname)
    a=np.array([src[k].coord for k in ('N','CA','C')])
    b=np.array([dest[k].coord for k in ('N','CA','C')])
    u,_,v=np.linalg.svd((a-a.mean(0)).T@(b-b.mean(0)))
    adjust=np.eye(3)
    adjust[-1,-1]=np.linalg.det(u@v)
    R=u@adjust@v
    shift=b.mean(0)-a.mean(0)@R
    atom=src['CB'].copy()
    atom.coord=np.asarray(atom.coord@R+shift,dtype=np.float32)
    distance=float(np.linalg.norm(atom.coord-dest['CA'].coord))
    assert 1.35<distance<1.72,(n,distance)
    dest.add(atom)
    moves.append(dict(position=n,CA_CB_A=distance,local_backbone_rms_A=float(np.sqrt(np.sum((a@R+shift-b)**2)/3))))
assert all('CB' in q or q.resname=='GLY' for q in design)
assert all(np.array_equal(a.coord,original_coords[a.full_id[2:]]) for a in m.get_atoms() if a.full_id[2:] in original_coords)
out=root/'archive-design1-cb.pdb'
io=PDBIO()
io.set_structure(m)
io.save(str(out))
for p in ['design.json','generation-inputs.json']:
 d=json.load(open(p))
 if p=='design.json':
    for q in d.values():q['input']=str(out)
 else:d['cross_domain']['input_pdb']=str(out)
 Path(p).write_text(json.dumps(d,indent=2)+chr(10))
evidence=dict(source=str(source),source_sha256=sha(source),folded_donor=str(donor),folded_donor_sha256=sha(donor),result=str(out),result_sha256=sha(out),CB_grafted=moves,all_existing_coords_unchanged=True)
Path('cb-repair-proof.json').write_text(json.dumps(evidence,indent=2)+chr(10))
print(len(moves),'CB transferred by N/CA/C local superposition')
