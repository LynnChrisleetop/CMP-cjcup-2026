from pathlib import Path
import re,json,time
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent
for _ in range(120):
 state=json.loads((r/'status.json').read_text())['stage']
 if state=='complete':break
 if state=='failed':raise RuntimeError('BoltzGen generation failed')
 time.sleep(5)
else:raise TimeoutError('generation')
rows=[]
for f in sorted((r/'outputs/intermediate_designs_inverse_folded').glob('*.cif')):
 m=MMCIFParser(QUIET=True).get_structure(f.stem,f)[0]
 c=m['D'] if 'D' in m else next(c for c in m if len(c)==76)
 s=''.join(seq1(x.resname) for x in c if 'CA' in x)
 assert len(s)==76 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
 rows.append(dict(id=f.stem,sequence=s,structure=str(f),unpaired_cys=s.count('C'),sequon=bool(re.search(r'N[^P][ST]',s))))
assert len(rows)>=2
(r/'generated.json').write_text(json.dumps(rows,indent=2))
eligible=[x for x in rows if not x['unpaired_cys'] and not x['sequon']]
assert eligible
(r/'selection.json').write_text(json.dumps(eligible[0],indent=2))
(r/'esm/inputs/sequences.json').write_text(json.dumps({eligible[0]['id']:eligible[0]['sequence']}))
print([(x['id'],x['sequon']) for x in rows],flush=True)
