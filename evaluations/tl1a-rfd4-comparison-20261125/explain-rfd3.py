from pathlib import Path
import sys,csv
sys.argv=['screen.py','rfd3_arm']
f=Path('screen.py').resolve()
m={'__file__':str(f)}
exec(f.read_text().split("try:\n state('waiting_generation')")[0],m)
a=[]
for x in m['rd'](m['d']/'generated.json'):
 t,b=m['split'](m['cif'].get_structure(x['id'],x['source'])[0])
 pairs,_=m['pairs'](t,b,(0,1,2),backbone_only=True)
 a.append(dict(candidate_id=x['id'],backbone=x['backbone'],target_contact_residues=len({(c,j) for c,j,_ in pairs}),hotspot_contacts=x['patch_contacts'],geometry_pass=x['geometry_pass']))
with open('rfd3-screen-registry.tsv','w',newline='') as f:
 w=csv.DictWriter(f,a[0],delimiter='\t');w.writeheader();w.writerows(a)
print(a[::2])
