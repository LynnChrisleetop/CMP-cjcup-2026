from pathlib import Path
import json,ast
import numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
i=r.parents[4]/'runs/IL7RA'
v=i/'interface-consensus-20261122'
execution={'__file__':str(v/'review_complex.py')}
base=(v/'review_complex.py').read_text().split('\nrows=[]\n',1)[0]
base=base.replace("out=r/'interface-review';out.mkdir(exist_ok=True)",f"out=Path({str(r/'interface-review')!r});out.mkdir(exist_ok=True)")
exec(compile(base,'review','exec'),execution)
parser=PDBParser(QUIET=True)
t=ast.parse((i/'shared-face03-recheck-20261122/evaluate_esm.py').read_text())
exec(compile(ast.Module(body=[x for x in t.body if isinstance(x,ast.FunctionDef) and x.name in ('ca','compare')],type_ignores=[]),'align','exec'))
sid='OF3_seed43_01'
ref=r.parent/'OF3_seed43/input.pdb'
seq=json.loads((r/'inputs/sequences.json').read_text())[sid]
rows=[]
for seed in (46,47):
 d=r/f'seed{seed}'/sid
 with np.load(d/'confidence-native.npz') as x:
  item=execution['score'](sid,'ESMFold2',str(seed),d/'model.cif',x['pae_angstrom'],ref,seq)
 rows.append(item)
(r/'structure-review.json').write_text(json.dumps(rows,indent=2))
for x in rows:print(x['replicate'],x['ipSAE']['10'],x['pose_RMSD_A'],x['contacts_uniprot'])
