import json,hashlib
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser,MMCIFParser
root=Path(__file__).resolve().parent
P=PDBParser(QUIET=True);C=MMCIFParser(QUIET=True)
def coords(a):
    return np.array([x.coord for x in a])
def heavy(ent):
    return coords([x for x in ent.get_atoms() if x.element not in ('H','D')])
def fit(a,b):
    aa,bb=a.mean(0),b.mean(0);u,_,v=np.linalg.svd((b-bb).T@(a-aa))
    r=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return r,aa-bb@r
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
results={}
for arm,q in json.loads((root/'selected-routes.json').read_text()).items():
    p=root/arm; full={}
    path=Path(q['coords']); pose=C.get_structure('binder',path)[0]; b=heavy(pose['D'])
    core=json.loads((p/'alternate-preregister.json').read_text())['alignment_core_uniprot']
    for f in sorted((p/'conformers').glob('*.pdb')):
        t=P.get_structure(f.stem,f)[0]['A']
        rot,trans=fit(coords([t[n-20]['CA'] for n in core]),coords([pose['A'][n-20]['CA'] for n in core]))
        distances=cdist(b@rot+trans,coords([t[n-20]['ND2'] for n in (49,65,151,182,232,233)]))
        full[f.stem]={'source_sha256':h(f),'attachment_A':dict(zip((49,65,151,182,232,233),distances.min(0))),
          'N182_hypothetical_radial_envelope_clearance_A':{r:float(distances[:,3].min()-r) for r in (5,8,12)},
          'C_terminus_endpoint_A':float(cdist(b@rot+trans,[t[219]['C'].coord]).min())}
    apo=P.get_structure('apo',p/'public/3UP1.pdb')[0]['B']
    keys=[n-20 for n in core if n-20 in apo and 'CA' in apo[n-20] and apo[n-20].resname==pose['A'][n-20].resname]
    rot,trans=fit(coords([pose['A'][n]['CA'] for n in keys]),coords([apo[n]['CA'] for n in keys]))
    o=np.vstack([heavy(r) for r in apo if r.resname=='NGA'])@rot+trans
    results[arm]={'pose_sha256':h(path),'aux_3UP1_S153_O_glycan_clearance_A':float(cdist(b,o).min()),
                  'N182_note':'Hypothetical spherical envelopes centered at ND2, separate sensitivity screen; not glycan structure or occupancy.',
                  'frames':full}
(root/'selected-glycan-scenarios.json').write_text(json.dumps(results,indent=2)+'\n')
for k,v in results.items():print(k,'N182 minimum',min(f['attachment_A'][182] for f in v['frames'].values()),'O glycan',v['aux_3UP1_S153_O_glycan_clearance_A'])
