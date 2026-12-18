
import json,itertools
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
old=r.parent/'esmfold2-calibration-20261120/predictions'
sid='alt80_design_3_0'
gate=json.loads((r/'decision-criteria.json').read_text())
parser=PDBParser(QUIET=True)
def elements(chain):
    a=[];ix=[]
    for j,res in enumerate(chain):
        for atom in res:
            if atom.element not in ('H','D'):
                a.append(atom.coord)
                ix.append(j)
    return np.array(a),np.array(ix)
def read(d):
    m=parser.get_structure(d.name,d/'model.pdb')[0]
    assert [len(m[c]) for c in 'ABCD']==[180,180,180,80]
    ca=[np.array([z['CA'].coord for z in m[c]]) for c in 'ABCD']
    binder,bi=elements(m['D'])
    contacts=set(); clash=0; gly=[]
    for k,c in enumerate('ABC'):
        xyz,ix=elements(m[c])
        ds=cdist(binder,xyz)
        b,t=np.where(ds<5)
        contacts.update(zip([k]*len(b),ix[t].tolist(),bi[b].tolist()))
        clash+=int((ds<1.5).sum())
        for pos in (133,229):
            res=list(m[c])[pos-72]
            assert res.resname=='ASN'
            distances=np.linalg.norm(binder-res['ND2'].coord,axis=1)
            i=int(np.argmin(distances))
            gly.append(dict(chain=c,UniProt=pos,distance_A=float(distances[i]),binder_residue=int(bi[i])+1))
    rr=json.loads((d/'result.json').read_text())
    with np.load(d/'confidence-native.npz') as f: pae=f['pae_angstrom']
    assert pae.shape==(620,620) and np.isfinite(pae).all()
    ti=np.array([k*180+j for k,j,b in sorted(contacts)],dtype=int)
    bb=np.array([540+b for k,j,b in sorted(contacts)],dtype=int)
    pa=np.concatenate([pae[ti,bb],pae[bb,ti]])
    rr.update(contact_count=len(contacts),contact_PAE_median_A=float(np.median(pa)) if len(pa) else None,
              contact_PAE_below_10_fraction=float(np.mean(pa<10)) if len(pa) else 0,
              minimum_glycosite_ND2_A=min(x["distance_A"] for x in gly),glycosite_distances=gly,clash_pairs_below_1_5A=clash,
              epitope_uniprot=sorted({j+72 for k,j,b in contacts}))
    return rr,ca,contacts
def fit(x,y):
    xc=x.mean(0);yc=y.mean(0);u,_,v=np.linalg.svd((x-xc).T@(y-yc));d=np.eye(3);d[2,2]=np.linalg.det(u@v)
    a=u@d@v
    return a,yc-xc@a
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
ref,refca,refcontacts=read(old/sid)
def compare(ca,contacts,refca=refca,refcontacts=refcontacts):
    vals=[]
    # Resolve homotrimer chain symmetry; trim the most mobile fifth of target positions.
    x=np.concatenate(ca[:3])
    for perm in itertools.permutations(range(3)):
        y=np.concatenate([refca[i] for i in perm]);a,b=fit(x,y)
        mask=np.argsort(np.linalg.norm(x@a+b-y,axis=1))[:432]
        a,b=fit(x[mask],y[mask]);p=rms(ca[3]@a+b,refca[3])
        mapped={(perm[k],j,z) for k,j,z in contacts}
        j=len(mapped&refcontacts)/max(1,len(mapped|refcontacts))
        vals.append((rms(x[mask]@a+b,y[mask]),p,j))
    m=min(z[0] for z in vals)
    return min((z for z in vals if z[0]<=m+.25),key=lambda z:z[1])
controls=[read(old/i)[0] for i in ['d20_v12_02','d20_v12_07']]
rows=[]
by_seed={}
for seed in gate['seed_panel']:
    d=old/sid if seed==42 else r/f'seed{seed}'/sid
    if not (d/'result.json').exists():continue
    x,ca,c=read(d)
    assert x['seed']==seed and all(x[k]==ref[k] for k in ['msa_sha256','loops','samples','sampling_steps','precision'])
    tr,br,j=compare(ca,c)
    x.update(target_core_CA_RMSD_A=tr,binder_pose_CA_RMSD_A=br,contact_Jaccard=j,
             seed_gate_pass=(x['ipSAE']['10']>=gate['minimum_ipSAE10'] and br<=gate['maximum_target_aligned_binder_CA_RMSD_A'] and j>=gate['minimum_symmetry_mapped_contact_Jaccard'] and x['minimum_glycosite_ND2_A']>=gate['minimum_glycosite_ND2_A'] and x['clash_pairs_below_1_5A']==0))
    rows.append(x)
    by_seed[seed]=(ca,c)
pairwise=[]
for i,j in itertools.combinations(by_seed,2):
    tr,pr,overlap=compare(*by_seed[j],*by_seed[i])
    pairwise.append(dict(seed_reference=i,seed_prediction=j,target_core_RMSD_A=tr,binder_pose_RMSD_A=pr,contact_Jaccard=overlap))
(r/'pose-review.json').write_text(json.dumps(dict(alt80=rows,seed42_primary_backup=controls,pairwise_alt80=pairwise),indent=2))
for x in rows+controls:print({k:x.get(k) for k in ['id','seed','ipSAE','contact_count','contact_PAE_median_A','contact_PAE_below_10_fraction','binder_pose_CA_RMSD_A','contact_Jaccard','minimum_glycosite_ND2_A','clash_pairs_below_1_5A','seed_gate_pass']})
