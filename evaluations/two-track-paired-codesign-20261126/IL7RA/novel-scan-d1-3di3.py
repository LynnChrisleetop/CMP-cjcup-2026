import json,sys,itertools,copy,csv
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, MMCIFIO
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
p=Path(__file__).resolve().parent
ev=p.parents[1]
old=ev/'two-track-dual-glycan-20261126/IL7RA'
sys.path.insert(0,str(ev/'two-track-calibration-20261125/independent'))
from screen import physical_summary
P=PDBParser(QUIET=True);C=MMCIFParser(QUIET=True)
audit=json.loads((old/'route-a/surface-audit.json').read_text())
frames={x.stem:P.get_structure(x.stem,x)[0]['A'] for x in (old/'route-a/conformers').glob('*.pdb')}
home=frames['lead62']
reference=[]
rlist=list(home)
bb={'N','CA','C','O'}
def arr(a):return np.array([x.coord for x in a])
def xyz(c):return arr([a for a in c.get_atoms() if a.element not in ('H','D')])
def ca(c):return arr([r['CA'] for r in c])
def rot(a,b):
 ac=a.mean(0);bc=b.mean(0);u,s,v=np.linalg.svd((b-bc).T@(a-ac));r=u@np.diag([1,1,np.linalg.det(u@v)])@v;return r,ac-bc@r
def basis(axis,hint):
 z=axis/np.linalg.norm(axis); x=hint-hint.dot(z)*z
 x=x/np.linalg.norm(x); return np.stack((x,np.cross(z,x),z),axis=1)
def map_aux(pid,chain,off,domain):
 m=P.get_structure(pid,old/'route-a/public'/f'{pid}.pdb')[0];c=m[chain]
 keys=[i for i in (range(30,101) if domain=='D1' else range(130,206))
       if i-off in c and 'CA' in c[i-off] and c[i-off].resname==home[i-20].resname and i not in (138,151,152,153,182)]
 R,t=rot(arr([home[i-20]['CA'] for i in keys]),arr([c[i-off]['CA'] for i in keys]))
 return m,R,t,keys
old_foot=[set(v) for k,v in audit['prior_footprints'].items() if not k.startswith('prior_D2')]
draft=ev.parent/'submissions/IL7RA'
latest=sorted(draft.glob('*_v12'))[-1] if list(draft.glob('*_v12')) else sorted(draft.glob('*_v09'))[-1]
draft_ids={r['name'] for r in csv.DictReader((latest/'sequences.csv').open())}
baseline=json.loads((old/'baseline-glycan-audit.json').read_text())['candidates']
for name,row in baseline.items():
 if name not in draft_ids:continue
 m=P.get_structure(name,row['source'])[0]
 b=xyz(m['D']);old_foot.append({i+21 for i,r in enumerate(m['A']) if cdist(xyz(r),b).min()<4.5})

old_path=ev/'two-track-surface-direction-20261126/IL7RA'
old_scans=json.loads((old_path/'whole-binder-audit.json').read_text())['successful']
old_foot.extend(set(x['footprint']) for x in old_scans)
old_directions=[np.array(x['orientation_axis']) for x in old_scans]
shapes=[]
near=np.array([1.,0.,0.])
for file in sorted((p/'shape-probes').glob('*.pdb')):
 b0=next(P.get_structure(file.stem,file)[0].get_chains())
 residues=[r for r in b0 if 'CA' in r and {'N','CA','C','O'} <= {a.name for a in r}]
 for axis_index in range(3):
  for sign in (-1,1):
   b=b0.copy()
   for r in list(b):
    if 'CA' not in r or not {'N','CA','C','O'} <= {a.name for a in r}:b.detach_child(r.id)
   c=ca(b)
   assert 30<=len(c)<=80
   _,_,u=np.linalg.svd(c-c.mean(0),full_matrices=False)
   axis=sign*u[axis_index]
   v=(c-c.mean(0))@axis
   face=c[np.argsort(v)[:max(5,len(c)//9)]].mean(0)
   bas=basis(axis,u[(axis_index+1)%3])
   shapes.append((str(file),b,(c-face)@bas,(xyz(b)-face)@bas,face,bas))
assert shapes
frame_atoms={k:xyz(t) for k,t in frames.items()}
siteidx=(49,65,151,182,232,233)
frame_attach={k:arr([v[i-20]['ND2'] for i in siteidx]) for k,v in frames.items()}
all_ca=ca(home)
oldaxes=[np.array(json.loads((old/r/'alternate-preregister.json').read_text())['patch']['axis']) for r in ('route-a','route-b')]
rank=[];counts={}; saved=[]; rejected=[]
for domain in ('D1',):
 g,R,t,keys=map_aux('3DI3','B',20,domain); sugar=np.vstack([xyz(g[ch])@R+t for ch in 'CDE'])
 aux=[('3DI3','B',xyz(g['B'])@R+t,len(keys))]
 for pid,ch,off in [('3UP1','A',20),('3UP1','B',20),('5J11','B',0)]:
  x,r,z,kk=map_aux(pid,ch,off,domain)
  aux.append((pid,ch,xyz(x[ch])@r+z,len(kk)))
 core=list(range(30,101) if domain=='D1' else range(130,206))
 transforms={k:rot(arr([f[i-20]['CA'] for i in core]),arr([home[i-20]['CA'] for i in core])) for k,f in frames.items()}
 for patch in (a for a in audit['corridors'] if a['domain']==domain):
  ids=patch['anchors_uniprot']; anchor=all_ca[np.array(ids)-21]; cen=anchor.mean(0); axis=np.array(patch['axis'])
  side=anchor[0]-anchor[-1]; bas=basis(axis,side)
  for path,b,c,a,face,source_bas in shapes:
   for deg in range(0,360,30):
    q=np.radians(deg);v=np.array([np.cos(q),np.sin(q),0.]); tangent=bas@v
    for pitch in (-45,-15,15,45):
     w=np.radians(pitch); out=np.cos(w)*axis+np.sin(w)*tangent; new=basis(out,tangent)
     if max(float(out.dot(x)) for x in old_directions)>.90:continue
     for shift, lateral in itertools.product(np.arange(6.5, 9.51, 0.25), (-2.,-1.5,-1.,-.5,0.,.5,1.,1.5,2.)):
      loc=cen+shift*axis+lateral*tangent
      mark=c@new.T+loc
      if (cdist(mark,all_ca)<8).sum()<13:continue
      counts['CA_pairs_pass']=counts.get('CA_pairs_pass',0)+1
      moved=a@new.T+loc
      h=cdist(anchor,moved).min(1)
      hit=[ids[i] for i,vv in enumerate(h) if vv<6.5]
      if len(hit)<3 or any(not set(g)&set(hit) for g in patch['contact_clusters']): continue
      counts['anchor_CA_proxy_pass']=counts.get('anchor_CA_proxy_pass',0)+1
      if cdist(moved,frame_atoms['lead62']).min()<1.5:continue
      counts['primary_receptor_clear']=counts.get('primary_receptor_clear',0)+1
      if cdist(moved,sugar).min()<2.0:continue
      counts['resolved_glycan_clear']=counts.get('resolved_glycan_clear',0)+1
      if any(cdist(moved,xy).min()<1.5 for _,_,xy,_ in aux):continue
      counts['public_receptor_clear']=counts.get('public_receptor_clear',0)+1
      dm=cdist(moved,frame_attach['lead62']).min(0)
      tag=float(cdist(moved,[home[219]['C'].coord]).min())
      if dm.min()<5 or tag<12:continue
      counts['attachment_and_tag_clear']=counts.get('attachment_and_tag_clear',0)+1
      counts['full_binder_home_steric_pass']=counts.get('full_binder_home_steric_pass',0)+1
      by=[]
      for frame,(r0,t0) in transforms.items():
       m=moved@r0+t0;ta=frames[frame]
       clr=float(cdist(m,frame_atoms[frame]).min()); ag=cdist(m,frame_attach[frame]).min(0)
       contacts={i for i in ids if cdist(xyz(ta[i-20]),m).min()<=5}
       if clr>=1.5 and ag.min()>=5 and len(contacts)>=3 and all(contacts&set(g) for g in patch['contact_clusters']):
        by.append(frame)
      if len(by)<3: continue
      counts['distributed_heavy_contact_frames_pass']=counts.get('distributed_heavy_contact_frames_pass',0)+1
      model=home.get_parent().copy()
      cb=b.copy();cb.detach_parent();cb.id='D'
      for atom in cb.get_atoms():atom.coord=(atom.coord-face)@source_bas@new.T+loc
      model.add(cb)
      ph,_=physical_summary([model['A']],model['D'])
      fp={i+21 for i,r in enumerate(home) if cdist(xyz(r),moved).min()<4.5}
      nov=max(len(fp&x)/max(1,len(fp|x)) for x in old_foot)
      flags=[key for key,passed in (('contact_burial',ph['binder_residues']>=4 and ph['target_residues']>=4 and ph['binder_backbone_burial_A2']>=80),('distinct_footprint',nov<=.2)) if not passed]
      if flags:
       rejected.append(dict(geometry=ph,footprint=sorted(fp),footprint_J=nov,design_anchors=ids,shift=shift,source=path,failures=flags))
       continue
      name=f'scan{len(saved):03d}'
      outp=p/f'{name}.cif'
      io=MMCIFIO();io.set_structure(model);io.save(str(outp))
      saved.append(dict(id=name,coords=str(outp),original_shape=path,patch=patch,rotation_deg=deg,tilt_deg=pitch,
        axial_translation_A=shift,lateral_translation_A=lateral,orientation_axis=out.tolist(),steric_observed_glyco_A=float(cdist(moved,sugar).min()),
        attachments=dict(zip(siteidx,dm.tolist())),tag_distance_A=tag,footprint=sorted(fp),footprint_J=nov,
        closest_prior_approach_cos=max(float(out.dot(x)) for x in oldaxes),frames=by,geometry=ph,
        aux_approach_checks=[dict(PDB=pp,chain=ch,clearance_A=float(cdist(moved,xy).min()),mapped_CA=n) for pp,ch,xy,n in aux]))
      if len(saved)>=24:break
     if len(saved)>=24:break
    if len(saved)>=24:break
   if len(saved)>=24:break
  if len(saved)>=24:break
 if len(saved)>=24:break
result=dict(status='complete',counts=counts,archived_shapes=len(shapes),patches=sum(x['domain']=='D1' for x in audit['corridors']),draft=str(latest),
            successful=saved,rejected_after_full_contacts=rejected,interpretation='rigid whole-binder placement feasibility, no affinity inference')
(p/'whole-binder-audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='successful'}),'passing',len(saved))
