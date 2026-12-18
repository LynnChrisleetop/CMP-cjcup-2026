from pathlib import Path
p=Path.cwd()
prior=p.parents[1]/'two-track-surface-direction-20261126/IL7RA'
s=(prior/'whole-scan.py').read_text()
start=s.index('for idx,route in enumerate')
end=s.index('assert shapes',start)
s=s[:start]+'''for file in sorted((p/'shape-probes').glob('*.pdb')):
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
''' + s[end:]
pos=s.index('shapes=[]')
s=s[:pos]+'''
old_path=ev/'two-track-surface-direction-20261126/IL7RA'
old_scans=json.loads((old_path/'whole-binder-audit.json').read_text())['successful']
old_foot.extend(set(x['footprint']) for x in old_scans)
old_directions=[np.array(x['orientation_axis']) for x in old_scans]
''' + s[pos:]
s=s.replace('D1\',\'D2','D1\',\'D2')
s=s.replace("    for pitch in (-30,0,30):","    for pitch in (-45,-15,15,45):")
s=s.replace("     for shift in (0,2,4,6):","     for shift in (-2,0,2,4):")
s=s.replace("     for shift in (-2,0,2,4):","     if max(float(out.dot(x)) for x in old_directions)>.90:continue\n     for shift in (-2,0,2,4):")
s=s.replace("draft.glob('*_v10')","draft.glob('*_v12')")
s=s.replace("      if cdist(moved,sugar).min()<1.5:continue","      if cdist(moved,sugar).min()<2.0:continue\n      if any(cdist(moved,xy).min()<1.5 for _,_,xy,_ in aux):continue")
s=s.replace("moved,frame_attach['lead62']).min(0)", "moved,frame_attach['lead62']).min(0)")
s=s.replace("if ph['binder_residues']<4", "if ph['binder_residues']<4") 
s=s.replace("axis=np.array(patch['axis'])","axis=np.array(patch['axis'])")
(p/'novel-scan.py').write_text(s)
