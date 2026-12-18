from pathlib import Path
import json
from Bio.PDB import MMCIFParser,PDBIO,MMCIFIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
r=Path(__file__).resolve().parent
p=r.parents[3]
v=p/'runs/TL1A/of3-design2_0-interface-v8-20261118'
m=json.loads((v/'d20_v8_03.manifest.json').read_text())
d=MMCIF2Dict(str(Path(m['output_dir'])/m['samples'][0]['structure']))
d['_atom_site.occupancy']=['1.0']*len(d['_atom_site.id'])
w=MMCIFIO();w.set_dict(d);w.save(str(r/'source_with_occupancy.cif'))
st=MMCIFParser(QUIET=True).get_structure('m',r/'source_with_occupancy.cif')
assert {c.id:len(list(c)) for c in st[0]}==dict(A=164,B=164,C=164,D=80)
w=PDBIO();w.set_structure(st);w.save(str(r/'source_OF3.pdb'))
sequence=next(x['sequence'] for x in json.loads((r.parent/'selection.json').read_text()) if x['id']=='d20_v8_03')
(r/'sequence.txt').write_text(sequence)
