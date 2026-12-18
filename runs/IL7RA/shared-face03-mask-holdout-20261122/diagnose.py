from pathlib import Path
import json
from collections import Counter
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist

r=Path(__file__).resolve().parent
i=r.parent
old=i/'shared-face03-recheck-20261122'
v=i/'interface-consensus-20261122'
sid='shared_face_03'
parser=PDBParser(QUIET=True)
def contact(path):
    chains=list(parser.get_structure('complex',path)[0])
    residues=[[z for z in c if 'CA' in z] for c in chains]
    assert list(map(len,residues))==[219,80]
    atom_data=[[(k,a) for k,z in enumerate(c) for a in z if a.element in 'CNOS'] for c in residues]
    coords=[[a.coord for k,a in c] for c in atom_data]
    ds=cdist(*coords)
    hits=np.argwhere(ds<=5)
    pairs={(atom_data[0][a][0],atom_data[1][b][0]) for a,b in hits}
    return pairs,ds,atom_data
refs=json.loads((v/'interface-review/summary.json').read_text())
ref_pairs={}
for x in refs:
    if x['id']==sid and x['engine'] in ['AF2','OF3']:
        name=x['engine']+'_'+x['replicate']
        ref_pairs[name]=contact(v/'interface-review'/sid/name/'model.pdb')[0]
core={p for p,n in Counter(p for pairs in ref_pairs.values() for p in pairs).items() if n>=4}
assert core and len(ref_pairs)==6
def named(pairs):
    return sorted((a+21,b+1) for a,b in pairs)
rows=[]
for seed,mode in ((43,'archive'),(43,'swap'),(49,'archive'),(49,'swap')):
    d=(r.parent/'shared-face03-seed-audit-20261122'/f'seed{seed}' if mode=='archive' else r/f'{mode}-{seed}')/sid
    if not (d/'result.json').exists(): continue
    meta=json.loads((d/'result.json').read_text())
    pairs,_,_=contact(d/'model.pdb')
    z=np.load(d/'confidence-native.npz')
    plddt=z['plddt'].reshape(-1)
    assert len(plddt)==299
    pae=z['pae_angstrom']
    def mean_pae(ps):
        if not ps: return [None,None]
        a,b=np.array(sorted(ps)).T
        b=b+219
        return [round(float(pae[a,b].mean()),2),round(float(pae[b,a].mean()),2)]
    matches={k:len(pairs & p)/len(pairs | p) for k,p in ref_pairs.items()}
    rows.append(dict(seed=seed,mode=mode,ipSAE10=meta['ipSAE']['10'],ipTM=meta['global_ipTM'],target_pLDDT=float(plddt[:219].mean()),binder_pLDDT=float(plddt[219:].mean()),contact_pairs=len(pairs),consensus_pairs_matched=len(pairs&core),max_pair_jaccard=max(matches.values()),pair_jaccard=matches,contact_PAE_A=mean_pae(pairs),consensus_PAE_A=mean_pae(core),contacts=named(pairs),matched=named(pairs&core)))
_,ds,ats=contact(old/'af2-interface-repacked/model_1-final.pdb')
radius=dict(C=1.70,N=1.55,O=1.52,S=1.80)
ov=np.array([radius[a.element] for _,a in ats[0]])[:,None]+np.array([radius[a.element] for _,a in ats[1]])-ds
clashes=[]
for a,b in np.argwhere(ov>.6):
    k,x=ats[0][a];l,y=ats[1][b]
    clashes.append(dict(target=[k+21,x.parent.resname,x.name],binder=[l+1,y.parent.resname,y.name],distance=float(ds[a,b]),overlap=float(ov[a,b])))
(r/'diagnostics.json').write_text(json.dumps(dict(reference_pairs=named(core),rows=rows,clashes=clashes),indent=2))
for row in rows:
    print({k:v for k,v in row.items() if k not in ('contacts','matched','pair_jaccard')})
print('core',len(core),'clash',clashes)
