from pathlib import Path
from atomworks.io import parse
from atomworks.io.utils.io_utils import to_cif_file
from rfproteina.utils.parse_presets import RCSB_WITH_METALS
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
import json,numpy as np
w=Path.cwd()
src=w.parents[1]/'runs/TL1A/tool-expansion-v14-20261118/inputs/target_core_ABC.pdb'
dst=w/'target_core_ABC.rfd4.cif'
obj=parse(str(src),config=RCSB_WITH_METALS.replace(altloc='first'))
models=[m[0] for m in obj['assemblies'].values()]
a=next(m for m in models if set(m.chain_id)==set('ABC'))
assert a.bonds is not None and len(a.bonds.as_array())>0 and 'charge' in a.get_annotation_categories()
assert np.isfinite(a.charge).all()
to_cif_file(a,str(dst),save_standard_annotations=True,chain_disambiguation='transformation_id')
s=PDBParser(QUIET=True).get_structure('src',src)[0]
q=MMCIFParser(QUIET=True).get_structure('new',dst)[0]
assert {c.id for c in q}==set('ABC')
checks=[]
for c in 'ABC':
 aa=list(s[c]);bb=list(q[c]);assert [r.id[1] for r in aa]==[r.id[1] for r in bb]
 assert [seq1(r.resname) for r in aa]==[seq1(r.resname) for r in bb]
 v=np.array([r['CA'].coord for r in aa]);z=np.array([r['CA'].coord for r in bb])
 rms=float(np.sqrt(((v-z)**2).sum(1).mean()));assert rms<.01
 checks.append(dict(chain=c,length=len(aa),CA_RMSD_A=rms))
assert all('CB' in q['A'][i] for i in (96,97))
(w/'rfd4-target-audit.json').write_text(json.dumps(dict(chains=checks,bonds=len(a.bonds.as_array()),formal_charge_sum=int(a.charge.sum()),hotspots_auth=[96,97]),indent=2))
print(checks)
