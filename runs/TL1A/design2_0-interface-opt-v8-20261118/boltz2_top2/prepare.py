from pathlib import Path
import json
from Bio.PDB import MMCIFParser,MMCIFIO
from Bio.SeqUtils import seq1,seq3
r=Path(__file__).resolve().parent
p=r.parents[3]
source=p/'runs/TL1A/boltzgen-v7-helical80-20261118/outputs/intermediate_designs_inverse_folded/design_2_0.cif'
original=(r.parent/'parent-sequence.txt').read_text().strip()
items=json.loads((r.parent/'selection.json').read_text())
for item in items:
 if item['id'] not in ['d20_v8_03','d20_v8_04']:continue
 st=MMCIFParser(QUIET=True).get_structure('p',source);chain=st[0]['A']
 assert ''.join(seq1(x.resname) for x in chain)==original
 for residue,aa in zip(chain,item['sequence']):
  residue.resname=seq3(aa).upper()
  for atom in list(residue):
   if atom.name not in ['N','CA','C','O']:residue.detach_child(atom.id)
 writer=MMCIFIO();writer.set_structure(st);out=r/'inputs'/(item['id']+'.cif');writer.save(str(out))
 st2=MMCIFParser(QUIET=True).get_structure('q',out)
 assert ''.join(seq1(x.resname) for x in st2[0]['A'])==item['sequence']
 (r/'inputs'/(item['id']+'.npz')).symlink_to(source.with_suffix('.npz'))
print('Top2 sequence and metadata checks PASS')
