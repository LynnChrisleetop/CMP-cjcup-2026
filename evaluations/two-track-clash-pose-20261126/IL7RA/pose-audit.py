from pathlib import Path
from Bio.PDB import PDBParser,MMCIFParser
from Bio.SeqUtils import seq1
import json,sys
import numpy as np
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
cfg=json.loads((r/'pair-config.json').read_text())
public=r.parents[1]/'two-track-dual-glycan-20261126/IL7RA/route-a/public'
P=PDBParser(QUIET=True)
C=MMCIFParser(QUIET=True)
def model(p):
    p=Path(p)
    return (C if p.suffix=='.cif' else P).get_structure('input',p)[0]
def rms(a,b):return float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1))))
def fit(a,b):
    a0,b0=a.mean(0),b.mean(0)
    u,_,v=np.linalg.svd((a-a0).T@(b-b0))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return rot,b0-a0@rot
def residues(c):return [x for x in c if 'CA' in x]
def ca(c):return np.array([x['CA'].coord for x in residues(c)])
def heavy(e):return np.array([x.coord for x in e.get_atoms() if x.element not in ('H','D')])
def sugar_audit(m,b,core,target_chain='A'):
    target=residues(m[target_chain])
    val={'site_ND2_distances_A':{n:float(cdist(b,[target[n-21]['ND2'].coord]).min()) for n in [49,65,151,182,232,233]},'terminal_anchor_min_A':float(cdist(b,[target[-1]['C'].coord]).min()),'references':{}}
    val['site_N182_hypothetical_radius_clearance_A']={rad:val['site_ND2_distances_A'][182]-rad for rad in (5,8,12)}
    for ref,c in [('3DI3','B'),('3UP1','B'),('5J11','B')]:
        p=model(public/f'{ref}.pdb')
        if c not in p:continue
        rec=p[c]
        offset=0 if ref=='5J11' else 20
        ca_xy=[(rec[n-offset]['CA'].coord,target[n-21]['CA'].coord) for n in core if n-offset in rec and 'CA' in rec[n-offset] and rec[n-offset].resname==target[n-21].resname]
        if len(ca_xy)<10:continue
        x,y=map(np.array,zip(*ca_xy))
        rot,trans=fit(x,y)
        endpoint=[n for n in [49,65,151,182,232,233] if n-offset in rec and 'ND2' in rec[n-offset] and rec[n-offset].resname=='ASN']
        summary=dict(core_sites=len(x),core_fit_A=rms(x@rot+trans,y),conformer_site_ND2_distances_A={n:float(cdist(b,[rec[n-offset]['ND2'].coord@rot+trans]).min()) for n in endpoint})
        for chain in p:
            if (ref=='3UP1' and chain.id!='B') or (ref=='5J11' and chain.id!='B'):continue
            gly=[res for res in chain if res.resname in ('NAG','NGA','MAN','BMA','FUC')]
            if not gly:continue
            d=cdist(b,np.vstack([heavy(res) for res in gly])@rot+trans)
            summary.setdefault('explicit_glycans_by_chain',{})[chain.id]=dict(nearest_A=float(d.min()),atom_pairs_below_2A=int((d<2).sum()))
        val['references'][ref]=summary
    return val
def audit(item,pred,pae_file):
    des=model(item['source']); obs=model(pred)
    observed_chains=list(obs.get_chains())
    assert len(observed_chains)==2
    tc,oc=(x.id for x in observed_chains)
    assert ''.join(seq1(x.resname) for x in residues(obs[tc]))==''.join(seq1(x.resname) for x in residues(des['A']))
    dt,db=ca(des['A']),ca(des[item['binder_chain']])
    ot,ob=ca(obs[tc]),ca(obs[oc])
    core=np.array(item['alignment_core_uniprot'])-21
    rot,trans=fit(ot[core],dt[core])
    targetfit=rms(ot[core]@rot+trans,dt[core]); obs_aligned=ob@rot+trans
    rb,tb=fit(db,obs_aligned)
    moved=float(np.linalg.norm(db.mean(0)-obs_aligned.mean(0)))
    angle=float(np.degrees(np.arccos(np.clip((np.trace(rb)-1)/2,-1,1))))
    d1=np.arange(0,96)
    d2=np.arange(118,219)
    contact_dist=cdist(heavy(obs[tc]),heavy(obs[oc]))
    actual=set(map(tuple,np.argwhere(cdist(ot,ob)<8)))
    intended=set(map(tuple,np.argwhere(cdist(dt,db)<8)))
    pae=np.load(pae_file)['pae_angstrom']
    assert pae.shape==(len(dt)+len(db),)*2
    assert ''.join(seq1(x.resname) for x in residues(obs[oc]))==item['sequence']
    def stats(pairs):
        values=np.array(sorted(pairs)).reshape((-1,2))
        i,j=values.T.astype(int)
        row={}
        for name,v in [('target_to_binder',pae[i,219+j]),('binder_to_target',pae[219+j,i])]:
            row[name]=dict(median=float(np.median(v)) if len(v) else None,p90=float(np.percentile(v,90)) if len(v) else None,below_10=int((v<10).sum()),total=len(v))
        return row
    return dict(predicted_target_chain=tc,predicted_binder_chain=oc,target_core_fit_A=targetfit,D1_CA_RMSD_after_core_fit_A=rms(ot[d1]@rot+trans,dt[d1]),D2_CA_RMSD_after_core_fit_A=rms(ot[d2]@rot+trans,dt[d2]),heavy_atom_pairs_below_1p5A=int((contact_dist<1.5).sum()),min_heavy_cross_chain_A=float(contact_dist.min()),binder_fixed_frame_RMSD_A=rms(db,obs_aligned),binder_alone_RMSD_A=rms(db@rb+tb,obs_aligned),binder_centroid_displacement_A=moved,binder_rotation_degrees=angle,contact_Jaccard=len(intended&actual)/max(1,len(intended|actual)),contact_PAE={k:stats(v) for k,v in [('intended',intended),('retained',intended&actual),('lost',intended-actual),('new',actual-intended),('predicted',actual)]},contact_pairs={k:[[int(i)+21,int(j)+1] for i,j in sorted(v)] for k,v in [('intended',intended),('predicted',actual)]},original_glycan=sugar_audit(des,heavy(des[item['binder_chain']]),item['alignment_core_uniprot']),predicted_glycan=sugar_audit(obs,heavy(obs[oc]),item['alignment_core_uniprot'],target_chain=tc),source=str(pred))
results={}
for item in cfg['candidates']:
    old=Path(item['blind_esm'])
    entries={'blind_ESM_seed75':audit(item,old/'model.pdb',old/'confidence-native.npz')}
    for condition in cfg['conditions']:
        af=r/'af2-pair'/item['id']/condition
        if (af/'model.pdb').exists():entries[condition]=audit(item,af/'model.pdb',af/'confidence.npz')
    results[item['id']]=entries
(r/'pose-audit.json').write_text(json.dumps(results,indent=2)+'\n')
for key,arms in results.items():
    for name,row in arms.items():
        print(key,name,*[round(row[k],3) for k in ['binder_fixed_frame_RMSD_A','binder_alone_RMSD_A','binder_centroid_displacement_A','binder_rotation_degrees','contact_Jaccard']])
