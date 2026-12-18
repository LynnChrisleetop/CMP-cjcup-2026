import csv,hashlib,json,re,sys
from pathlib import Path
from Bio.PDB import PDBIO,PDBParser
from Bio.SeqUtils import seq3
from scipy.spatial.distance import cdist
root=Path(__file__).resolve().parents[2]
old=root/'two-track-protocol-scaffold-20261125/TL1A/rfd3'
work=Path(__file__).resolve().parent/'fixed-backbone'
baseline=json.loads((old/'panel.json').read_text())[0]
source=Path(baseline['source'])
known={x['sequence'] for x in csv.DictReader((root.parent/'registry/candidates.tsv').open(),delimiter='\t')}
seq0=baseline['sequence']
coords=PDBParser(QUIET=True).get_structure('d',source)[0]
close={}
for chain in 'AC':
 d=cdist([r['CA'].coord for r in coords['D']],[a.coord for a in coords[chain].get_atoms() if a.element!='H'])
 close[chain]=[i+1 for i,v in enumerate(d.min(axis=1)) if v<=8]
pos=baseline['motif_positions']
lines=(old/'inverse/dual_2/seqs/dual_2.fa').read_text().splitlines()
options={}
for head,s in zip(lines[2::2],lines[3::2]):
 s=s.split('/')[-1].strip()
 m=re.search(r'(?<!global_)score=([0-9.]+)',head)
 if not m or len(s)!=80 or s in known or re.search(r'N[^P][ST]|C',s):continue
 assert all(s[i-1]==seq0[i-1] for i in pos)
 changed=[i+1 for i,(a,b) in enumerate(zip(s,seq0)) if a!=b]
 near=[p for p in changed if p in close['C']]
 if near: options[s]=(float(m.group(1)),changed,near)
order=sorted(options,key=lambda s:(options[s][0],-len(options[s][2]),s))
pick=order[:1]
if len(order)>1:
 pick.append(max(order[1:],key=lambda s:(sum(s[j-1]!=pick[0][j-1] for j in close['C']),len(options[s][2]),-options[s][0],s)))
panel=[]
audit=[]
for i,s in enumerate(pick,1):
 score,changed,near=options[s]
 cid=f'tl_dualmotif69_2_archived_variant{i}'
 path=work/f'{cid}.pdb'
 model=coords.copy()
 for j,r in enumerate(model['D']):
  if j+1 not in pos:
   for atom in list(r):
    if atom.name not in {'N','CA','C','O'}:r.detach_child(atom.id)
  r.resname=seq3(s[j]).upper()
 pdb=PDBIO();pdb.set_structure(model);pdb.save(str(path))
 panel.append(dict(baseline,id=cid,sequence=s,sequence_sha256=hashlib.sha256(s.encode()).hexdigest(),source=str(path),source_model=str(path),mpnn_score=score,role='rfd3_fixed_backbone_mechanism',nomination_role='archived_sequence_contrast'))
 audit.append(dict(id=cid,mpnn_score=score,changed_positions=changed,changed_neighbor_proximal_positions=near))
for name in ('panel.json','ledger-proposals.json'):
 (work/name).write_text(json.dumps(panel,indent=2)+'\n')
(work/'extra-controls.json').write_text(json.dumps([baseline['id']])+'\n')
(work/'selection-audit.json').write_text(json.dumps(dict(eligible=len(order),control=baseline['id'],motif_positions=pos,proximity_cutoff_A=8,positions=close,choices=audit),indent=2)+'\n')
print('prepared',len(panel),'candidates',len(order),'eligible')
