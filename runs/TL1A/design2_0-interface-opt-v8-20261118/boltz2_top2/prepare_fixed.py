from pathlib import Path
import json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import MMCIFIO,MMCIFParser
from Bio.SeqUtils import seq3,seq1
r=Path(__file__).resolve().parent
source=r.parents[1]/'boltzgen-v7-helical80-20261118/outputs/intermediate_designs_inverse_folded/design_2_0.cif'
for it in json.loads((r.parent/'selection.json').read_text()):
 if it['id'] not in ['d20_v8_03','d20_v8_04']:continue
 d=MMCIF2Dict(source);seq=it['sequence']
 d['_entity_poly.pdbx_seq_one_letter_code'][0]=seq
 for prefix,chainkey,numkey,compkeys in [
 ('_entity_poly_seq.','entity_id','num',['mon_id']),
 ('_pdbx_poly_seq_scheme.','asym_id','seq_id',['mon_id','pdb_mon_id','auth_mon_id']),
 ('_ma_qa_metric_local.','label_asym_id','label_seq_id',['label_comp_id']),
 ('_atom_site.','label_asym_id','label_seq_id',['label_comp_id'])]:
  for i,c in enumerate(d[prefix+chainkey]):
   if c!=('1' if chainkey=='entity_id' else 'A'):continue
   aa=seq3(seq[int(d[prefix+numkey][i])-1]).upper()
   for key in compkeys:
    if prefix+key in d:d[prefix+key][i]=aa
 keep=[i for i,c in enumerate(d['_atom_site.label_asym_id']) if c!='A' or d['_atom_site.label_atom_id'][i] in ['N','CA','C','O']]
 for k in list(d):
  if k.startswith('_atom_site.'):d[k]=[d[k][i] for i in keep]
 for k,v in d.items():
  if isinstance(v,list):d[k]=[x if x else '?' for x in v]
 w=MMCIFIO();w.set_dict(d);out=r/'inputs'/(it['id']+'.cif');w.save(str(out))
 st=MMCIFParser(QUIET=True).get_structure('x',out)
 assert ''.join(seq1(x.resname) for x in st[0]['A'])==seq
 assert [len(c) for c in st[0]]==[80,164,164,164]
 print(it['id'],'entity metadata and sequence PASS')
