from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import json
r=Path(__file__).resolve().parent
d=MMCIF2Dict(str(r/'checked/design.cif'))
rows=[]
for i,a in enumerate(d['_atom_site.label_atom_id']):
 if a!='CA':continue
 rows.append({'chain':d['_atom_site.label_asym_id'][i],'index':int(d['_atom_site.label_seq_id'][i]),'resname':d['_atom_site.label_comp_id'][i],'bfactor':float(d['_atom_site.B_iso_or_equiv'][i])})
counts={c:sum(x['chain']==c for x in rows) for c in 'ABC'}
hot=[x for x in rows if x['bfactor']==80]
assert counts==dict(A=164,B=164,C=164),counts
assert {(x['chain'],x['index'],x['resname']) for x in hot}=={('A',71,'MET'),('A',122,'PHE'),('A',148,'LEU')},hot
(r/'input-verification.json').write_text(json.dumps({'passed':True,'target_CA_counts':counts,'hotspots':hot},indent=2))
print('INPUT_MAPPING_PASS',counts,hot)
