from pathlib import Path
import json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
r=Path(__file__).resolve().parent;arm=json.loads((r/'arm.json').read_text())
d=MMCIF2Dict(str(r/'checked/design.cif'))
rows=[{'chain':d['_atom_site.label_asym_id'][i],'position':int(d['_atom_site.label_seq_id'][i]),'resname':d['_atom_site.label_comp_id'][i],'flag':float(d['_atom_site.B_iso_or_equiv'][i])} for i,a in enumerate(d['_atom_site.label_atom_id']) if a=='CA']
assert {ch:sum(x['chain']==ch for x in rows) for ch in 'ABC'}==dict(A=164,B=164,C=164)
positive={(x['chain'],x['position']) for x in rows if x['flag']==80}
negative={(x['chain'],x['position']) for x in rows if x['flag']==160}
assert positive=={('A',i) for i in arm['hotspots']}
assert negative=={(ch,i) for ch in 'ABC' for i in arm['negative']}
assert len(arm['ss'])==arm['length']
(r/'input-verification.json').write_text(json.dumps({'passed':True,'positive':sorted(positive),'negative':sorted(negative),'target_length':164,'binder_length':arm['length'],'secondary_structure_request':arm['ss'],'flags_are_input_annotations_not_pLDDT':True},indent=2))
print('INPUT PASS',arm['name'],flush=True)
