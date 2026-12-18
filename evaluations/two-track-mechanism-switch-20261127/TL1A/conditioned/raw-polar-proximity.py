from pathlib import Path
import json,sys
import numpy as np

w=Path(__file__).resolve().parent
screen=w/'screen.py'
scope={'__file__':str(screen)}
exec(compile(screen.read_text().split('\naudit=[]',1)[0],str(screen),'exec'),scope)
c=scope['c']
positions=c.read(w/'design.json')['coverage_polar_88']['select_hbond_acceptor']
rows={}
for name in c.read(w/'design.json'):
    path=next((w/'raw').glob('design_'+name+'_*_model_0.cif.gz'))
    normalized,base=scope['envelope'](path,name)
    donor_type={'LYS':{'NZ'},'ARG':{'NH1','NH2','NE'},'ASN':{'ND2'},'GLN':{'NE2'},'TRP':{'NE1'}}
    donors=[a for a in normalized['D'].get_atoms() if a.name in donor_type.get(a.parent.resname,set()) or
        a.name=='N' and a.parent.resname!='PRO']
    xyz=np.asarray([a.coord for a in donors])
    closest={}
    for key,atom_name in positions.items():
        a=normalized[key[0]][int(key[1:])][atom_name]
        distance=np.linalg.norm(xyz-a.coord,axis=1)
        i=int(np.argmin(distance))
        donor=donors[i]
        closest[f'{key}:{atom_name}']=dict(min_A=float(distance[i]),binder_residue=donor.parent.id[1],
                                           donor_atom=donor.name,donor_resname=donor.parent.resname)
    rows[name]=dict(closest_donor_proxy=closest,accepted_geometry=not base['rejections'])
c.dump(w/'raw-polar-proximity.json',dict(models=rows,scope='Raw RFD3 geometry. Distance-only donor proxies do not establish conditioned bond formation.'))
for label,obj in rows.items():
    print(label,{k:round(v['min_A'],2) for k,v in obj['closest_donor_proxy'].items()},obj['accepted_geometry'])
