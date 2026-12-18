
from pathlib import Path
import json
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
sid='alt80_design_3_0'
parser=PDBParser(QUIET=True)
def frame(cg,o,n):
    a=cg-n;a/=np.linalg.norm(a)
    b=o-n;b-=np.dot(a,b)*a;b/=np.linalg.norm(b)
    return np.stack([a,b,np.cross(a,b)],axis=1)
def rsframe(res):
    cg,o,n=[res[z].coord.astype(float) for z in ['CG','OD1','ND2']]
    return n,frame(cg,o,n)
def node(line,k):
    return (line[k+9:k+12].strip(),line[k+13],int(line[k+14:k+18]),line[k+18])
def lookup(m,key):
    name,c,i,ins=key
    return m[c][(' ' if name=='ASN' else 'H_'+name,i,ins)]
radius={'C':1.70,'O':1.52,'N':1.55,'S':1.80}
def atoms(residues):
    return [a for x in residues for a in x if a.element in radius]
def cloud(aa):return np.array([a.coord for a in aa])
def radii(aa):return np.array([radius[a.element] for a in aa])
def extract():
    result=[]
    for fid in ['4BYH','3SGK','5FJI','6ZR4']:
        f=r/(fid+'.pdb')
        m=parser.get_structure(fid,f)[0]
        links=[(node(l,8),node(l,38),l) for l in f.read_text().splitlines() if l.startswith('LINK')]
        for a,b,l in links:
            if a[0]!='ASN' or b[0]!='NAG' or l[12:16].strip()!='ND2' or l[42:46].strip()!='C1':continue
            nodes=[b]
            for parent in nodes:
                for x,y,_ in links:
                    if x==parent and y[0] in ('NAG','BMA','MAN','FUC','GAL','SIA','NDG','NAN') and y not in nodes:
                        nodes.append(y)
            if len(nodes)<3:continue
            pr=lookup(m,a);n,rot=rsframe(pr)
            rs=[lookup(m,k) for k in nodes]
            aa=atoms(rs)
            first_atom=next(i for i,x in enumerate(aa) if x.parent==rs[0] and x.name=='C1')
            assert 1.2<np.linalg.norm(aa[first_atom].coord-n)<1.65
            item=dict(template=fid,source_ASN=list(a),sugars=[x[0] for x in nodes])
            result.append((item,aa,(cloud(aa)-n)@rot,first_atom))
    return result
def rotate(x,org,axis,degrees):
    a=np.deg2rad(degrees)
    axis=axis/np.linalg.norm(axis)
    v=x-org
    return org+v*np.cos(a)+np.cross(axis,v)*np.sin(a)+np.outer(v@axis,axis)*(1-np.cos(a))
lib=extract();assert len(lib)>=5
(r/'template-inventory.json').write_text(json.dumps([x[0] for x in lib],indent=2))
rows=[]
for seed in [46,47,50]:
    source=Path({46: '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-i79t-recurrent-interface-20261123/contact_retained/ESM/seed46/tl_i79t_contact_53A/model.pdb', 47: '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-i79t-recurrent-interface-20261123/contact_retained/ESM/seed47/tl_i79t_contact_53A/model.pdb', 50: '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-i79t-recurrent-interface-20261123/contact_retained/ESM/seed50/tl_i79t_contact_53A/model.pdb'}[seed])
    model=parser.get_structure(str(seed),source)[0]
    binder=atoms(model['D']);bc=cloud(binder);br=radii(binder)
    picks={}
    for chain in 'ABC':
        site=list(model[chain])[61]
        assert site.resname=='ASN'
        tx=atoms(z for c in 'ABC' for z in model[c] if z is not site)
        tc=cloud(tx);tr=radii(tx)
        site_atoms=atoms([site]); keep=np.array([a.name not in {'ND2','CG'} for a in site_atoms])
        ranked=[]
        def sample(chi1,chi2,flex=False):
            site_xyz=cloud(site_atoms).astype(float)
            idx={a.name:i for i,a in enumerate(site_atoms)}
            end=[idx[z] for z in ['CG','OD1','ND2']]
            ca,cb=(site_xyz[idx[k]] for k in ['CA','CB'])
            site_xyz[end]=rotate(site_xyz[end],cb,cb-ca,chi1)
            cg=site_xyz[idx['CG']]
            site_xyz[end[1:]]=rotate(site_xyz[end[1:]],cg,cg-cb,chi2)
            org=site_xyz[idx['ND2']]
            rot=frame(cg,site_xyz[idx['OD1']],org)
            side=site_xyz[end]
            overlaps=radii(site_atoms)[end,None]+tr[None,:]-cdist(side,tc)
            side_clashes=int((overlaps>.6).sum()) if chi1 or chi2 else 0
            side_binder=int((radii(site_atoms)[end,None]+br[None,:]-cdist(side,bc)>.6).sum()) if chi1 or chi2 else 0
            if side_clashes or side_binder:return
            for meta,aa,xyz,c1 in lib:
                ar=radii(aa); nc=len(atoms([aa[0].parent]))
                variants=[(0,0,xyz)]
                if flex and meta['template'] in ['4BYH','3SGK']:
                    sugar1=aa[0].parent
                    sugar2=next(x.parent for x in aa if x.parent!=sugar1 and x.parent.resname=='NAG')
                    anchor=next(i for i,a in enumerate(aa) if a.parent==sugar1 and a.name=='O4')
                    pivot=next(i for i,a in enumerate(aa) if a.parent==sugar2 and a.name=='C1')
                    sub=[i for i,a in enumerate(aa) if a.parent!=sugar1 and not (a.parent.resname=='FUC' and a.parent.id[1]==10)]
                    orig=cdist(xyz,xyz)
                    vdw=ar[:,None]+ar[None,:]
                    no_original_overlap=(vdw-orig<=.6)
                    for root_twist in [-45,-30,-15,0,15,30,45]:
                        for distal in [-60,-40,-20,0,20,40,60]:
                            if not(root_twist or distal):continue
                            xx=rotate(xyz,xyz[c1],xyz[c1],root_twist)
                            xx[sub]=rotate(xx[sub],xx[pivot],xx[pivot]-xx[anchor],distal)
                            if np.any(no_original_overlap & (vdw-cdist(xx,xx)>.6)):continue
                            variants.append((root_twist,distal,xx))
                elif flex:continue
                for root_twist,distal,shape in variants:
                    for angle in [-35,-20,0,20,35]:
                        theta=np.deg2rad(angle); co,si=np.cos(theta),np.sin(theta)
                        twist=np.array([[1,0,0],[0,co,-si],[0,si,co]])
                        g=shape@twist@rot.T+org
                        db=cdist(g,bc)
                        ob=ar[:,None]+br[None,:]-db
                        dt=cdist(g,tc)
                        ot=ar[:,None]+tr[None,:]-dt
                        ds=cdist(g,site_xyz[keep])
                        os=ar[:,None]+radii(site_atoms)[keep][None,:]-ds
                        # Skip covalent and proximal local contacts with the attachment ASN; retain distal checks.
                        target_clashes=int((ot>.6).sum()+(os[nc:]>.6).sum())
                        bind_clashes=int((ob>.6).sum())
                        j,k=np.unravel_index(db.argmin(),db.shape)
                        row=dict(seed=seed,chain=chain,**meta,amide_axis_twist_deg=angle,root_link_twist_deg=root_twist,distal_link_twist_deg=distal,ASN_chi1_shift_deg=chi1,ASN_chi2_shift_deg=chi2,ASN_sidechain_environment_clashes=side_clashes,
                            C1_ND2_bond_A=float(np.linalg.norm(g[c1]-org)),
                            target_clashes=target_clashes+side_clashes,binder_clashes=bind_clashes+side_binder,
                            first_sugar_binder_clashes=int((ob[:nc]>.6).sum()),
                            nearest_binder_A=float(db[j,k]),
                            nearest_pair=[aa[j].parent.resname,aa[j].name,binder[k].parent.id[1],binder[k].name])
                        rows.append(row);ranked.append((row,aa,g,site_xyz))
        sample(0,0)
        if not any(x[0]['target_clashes']==0 and x[0]['binder_clashes']==0 for x in ranked):
            for chi1 in (0,-120,120):
                for chi2 in (-120,-90,-60,-30,0,30,60,90,120,180):
                    if chi1 or chi2:sample(chi1,chi2)
        if chain==min("ABC",key=lambda c:float(np.linalg.norm(bc-list(model[c])[61]["ND2"].coord,axis=1).min())):sample(0,0,flex=True)
        picks[chain]=min(ranked,key=lambda x:(x[0]['target_clashes'],x[0]['binder_clashes'],-x[0]['nearest_binder_A']))
    # Save independently best graft at each site, with explicit covalent link records.
    serial=max(int(l[6:11]) for l in source.read_text().splitlines() if l.startswith('ATOM'))
    base=[l for l in source.read_text().splitlines() if l.startswith(('ATOM','TER'))]
    links=[]; sugars=[]; con=[]
    for c,new in zip('ABC','GHI'):
        row,aa,g,site_xyz=picks[c]
        if row["ASN_chi1_shift_deg"] or row["ASN_chi2_shift_deg"]:
            site=list(model[c])[61]
            changed={a.name:xyz for a,xyz in zip(atoms([site]),site_xyz) if a.name in ["CG","OD1","ND2"]}
            base=[l[:30]+"".join(f"{v:8.3f}" for v in changed[l[12:16].strip()])+l[54:] if l.startswith("ATOM") and l[21]==c and int(l[22:26])==site.id[1] and l[12:16].strip() in changed else l for l in base]
        ids={}; first=None
        for a,xyz in zip(aa,g):
            key=a.parent.id
            if key not in ids:ids[key]=len(ids)+1
            ix=ids[key];serial+=1
            sugars.append(f'HETATM{serial:5d} {a.fullname} {a.parent.resname:3s} {new}{ix:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {a.element:>2s}')
            if ix==1 and a.name=='C1':first=serial
        nd=int(next(l[6:11] for l in base if l.startswith('ATOM') and l[21]==c and int(l[22:26])==list(model[c])[61].id[1] and l[12:16].strip()=='ND2'))
        con.append(f'CONECT{nd:5d}{first:5d}')
    (r/f'expanded-seed{seed}-N133-glycans.pdb').write_text('\n'.join(base+sugars+con+['END'])+'\n')
    inter={a+b:float(cdist(picks[a][2],picks[b][2]).min()) for a,b in [('A','B'),('A','C'),('B','C')]}
    (r/f'expanded-seed{seed}-joint.json').write_text(json.dumps({'representatives':{c:x[0] for c,x in picks.items()},'glycan_glycan_min_distance_A':inter},indent=2))
(r/'clash-panel-expanded.json').write_text(json.dumps(rows,indent=2))
for seed in [46,47,50]:
 for c in 'ABC':
    hits=[x for x in rows if x['seed']==seed and x['chain']==c];ok=[x for x in hits if x['target_clashes']==0]
    print(seed,c,len(hits),len(ok),sum(x['binder_clashes']==0 for x in ok),sum(x['first_sugar_binder_clashes']>0 for x in ok),min((x['nearest_binder_A'] for x in ok),default=None))
