
import pathlib,json
from Bio.PDB import MMCIFParser,PDBIO
from Bio.SeqUtils import seq1
r=pathlib.Path(__file__).resolve().parent
d=r/'fold-refs';d.mkdir(exist_ok=True);rows=[]
for p in sorted((r/'outputs/intermediate_designs_inverse_folded').glob('*.cif')):
 st=MMCIFParser(QUIET=True).get_structure(p.stem,p)
 ch=next(c for c in st[0] if len(c)==80);ch.id='D'
 seq=''.join(seq1(res.resname) for res in ch)
 assert len(seq)==80 and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
 dst=d/(p.stem+'.pdb');io=PDBIO();io.set_structure(ch);io.save(str(dst))
 rows.append(dict(id=p.stem,sequence=seq,backbone=str(dst),complex_design=str(p)))
assert len(rows)==8
(r/'fold-screen-selection.json').write_text(json.dumps(rows,indent=2))
