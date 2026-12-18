from pathlib import Path
import argparse, json
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

root=Path(__file__).resolve().parent
prior=root.parents[2]/'two-track-dual-glycan-20261126/IL7RA/route-a'
P=PDBParser(QUIET=True)
C=MMCIFParser(QUIET=True)
ref=P.get_structure('3DI3',prior/'public/3DI3.pdb')[0]
def array(atoms):return np.array([a.coord for a in atoms if a.element not in ('H','D')])
def fit(src,target):
    src0,target0=src.mean(0),target.mean(0)
    u,_,v=np.linalg.svd((src-src0).T@(target-target0))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return rot,target0-src0@rot
def rotate(x,origin,axis,degrees):
    angle=np.radians(degrees)
    return Rotation.from_rotvec(angle*axis/np.linalg.norm(axis)).apply(x-origin)+origin
def closest(x,y):return float(cdist(x,y).min())
def site_frame(r):return np.vstack([r[x].coord for x in ['CB','CG','ND2']])
def attach_ensemble(target):
    asn=target[162]
    assert asn.resname=='ASN'
    r,t=fit(site_frame(ref['B'][131]),site_frame(asn))
    source=array(ref['C'].get_atoms())
    original=source@r+t
    origin=asn['ND2'].coord
    original+=origin-(ref['B'][131]['ND2'].coord@r+t)
    axis=origin-asn['CG'].coord
    c1=ref['C'][('H_NAG',1,' ')]['C1'].coord@r+t+origin-(ref['B'][131]['ND2'].coord@r+t)
    occupied=np.vstack([array(res.get_atoms()) for res in target if res.id!=asn.id])
    for a in range(0,360,45):
        token=rotate(original,origin,axis,a)
        tilt=rotate(c1,origin,axis,a)-origin
        for b in range(0,360,60):
            y=rotate(token,origin,tilt,b)
            if closest(y,occupied)>=2.1:
                yield a,b,y

def audit(file,binder_chain='D'):
    parser=C if Path(file).suffix=='.cif' else P
    x=parser.get_structure('obj',file)[0]
    b=array(x[binder_chain].get_atoms())
    target=x['A']
    frames={f.stem:P.get_structure(f.stem,f)[0]['A'] for f in (prior/'conformers').glob('*.pdb')}
    result={}
    for name,frame in frames.items():
        core=list(range(30,101))
        core+=list(range(130,206))
        r,t=fit(np.array([target[i-20]['CA'].coord for i in core]),np.array([frame[i-20]['CA'].coord for i in core]))
        bb=b@r+t
        n151_src=[i for i in range(130,206) if i-20 in ref['B'] and 'CA' in ref['B'][i-20] and ref['B'][i-20].resname==frame[i-20].resname]
        rg,tg=fit(np.array([ref['B'][i-20]['CA'].coord for i in n151_src]),np.array([frame[i-20]['CA'].coord for i in n151_src]))
        n151=array(ref['C'].get_atoms())@rg+tg
        n182=[dict(torsion_rotation_degrees=[a,c],min_binder_A=closest(bb,sugar)) for a,c,sugar in attach_ensemble(frame)]
        result[name]=dict(n151_resolved_min_binder_A=closest(bb,n151),n182_available_conformations=len(n182),
            n182_compatible_conformations=sum(x['min_binder_A']>=2 for x in n182),n182_conformations=n182,
            nd2_attachment_min_A={j:closest(bb,[frame[j-20]['ND2'].coord]) for j in (49,65,151,182,232,233)},
            tag_anchor_min_A=closest(bb,[frame[219]['C'].coord]))
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('structure',type=Path)
    ap.add_argument('--binder-chain',default='D')
    ap.add_argument('--output',required=True,type=Path)
    a=ap.parse_args()
    rows=audit(a.structure,a.binder_chain)
    a.output.write_text(json.dumps(rows,indent=2)+'\n')
    for id,d in rows.items():
        print(id,d['n151_resolved_min_binder_A'],d['n182_compatible_conformations'],d['n182_available_conformations'])
