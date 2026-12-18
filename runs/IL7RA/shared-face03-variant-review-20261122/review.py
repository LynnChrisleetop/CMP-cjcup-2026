from pathlib import Path
import ast,json
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
r=Path(__file__).resolve().parent
i=r.parent
v=i/'interface-consensus-20261122'
old=i/'shared-face03-solublempnn-20261122'
def rd(p):return json.loads(p.read_text())
scope={'__file__':str(v/'review_complex.py')}
base=(v/'review_complex.py').read_text().split('\nrows=[]\n',1)[0]
base=base.replace("out=r/'interface-review';out.mkdir(exist_ok=True)",f"out=Path({str(r/'interface-review')!r});out.mkdir(exist_ok=True)")
exec(compile(base,'review','exec'),scope)
score=scope['score']
parser=PDBParser(QUIET=True)
t=ast.parse((i/'shared-face03-recheck-20261122/evaluate_esm.py').read_text())
exec(compile(ast.Module(body=[x for x in t.body if isinstance(x,ast.FunctionDef) and x.name in ('ca','compare')],type_ignores=[]),'align','exec'))
rows=[]
seqs=rd(r/'esm/inputs/sequences.json')
ref={x['id']:Path(x['backbone']) for x in rd(old/'fold-summary.json')}
for sid in seqs:
 d=old/'af2-complex'/sid
 for x in rd(d/'results.json'):
  m=x['model']
  with np.load(d/(m+'.npz')) as z: rows.append(score(sid,'AF2',m,d/(m+'.pdb'),z['pae_angstrom'],ref[sid],seqs[sid]))
 d=r/'esm/seed44'/sid
 if (d/'result.json').exists():
  with np.load(d/'confidence-native.npz') as z: rows.append(score(sid,'ESMFold2','seed44',d/'model.cif',z['pae_angstrom'],ref[sid],seqs[sid]))
sid='OF3_seed42_02'
o=r/'of3'/(sid+'.manifest.json')
if o.exists():
 m=rd(o);d=Path(m['output_dir'])
 for sample in m['samples']:
  conf=rd(d/sample['confidence']);mp=rd(d/sample['mapping'])
  token=[a['token_index'] for a in mp['atoms'] if a['atom_name']=='CA']
  assert len(token)==len(set(token))==299
  cif=MMCIF2Dict(str(d/sample['structure']))
  assert len(mp['atoms'])==len(cif['_atom_site.id'])
  lines=[]
  for j,a in enumerate(mp['atoms']):
   assert cif['_atom_site.label_atom_id'][j]==a['atom_name'] and cif['_atom_site.label_asym_id'][j]==a['chain_id']
   xyz=[float(cif['_atom_site.'+k][j]) for k in ('Cartn_x','Cartn_y','Cartn_z')]
   atom=(' '+a['atom_name']).ljust(4)
   rn=cif['_atom_site.label_comp_id'][j]
   lines.append(f"ATOM  {j+1:5d} {atom} {rn:3s} {a['chain_id']}{a['residue_number']:4d}    "+''.join(f'{x:8.3f}' for x in xyz)+f"  1.00  0.00          {a['element']:>2s}")
  pd=r/f"variant-of3-{sample['seed']}.pdb";pd.write_text('\n'.join(lines)+'\nEND\n')
  rows.append(score(sid,'OF3',f"seed{sample['seed']}",pd,np.array(conf['pae'])[np.ix_(token,token)],ref[sid],seqs[sid]))
vrows=[x for x in rd(v/'interface-review/summary.json') if x['id']=='shared_face_03' and x['engine']=='OF3']
rows.extend(dict(x,archived=True) for x in vrows)
def compared(x,y):
 def path(z):return (v if z.get('archived') else r)/'interface-review'/z['id']/(z['engine']+'_'+z['replicate'])/'model.pdb'
 a,b=[set(z['contacts_uniprot']) for z in (x,y)]
 return dict(left=[x[k] for k in ('id','engine','replicate')],right=[y[k] for k in ('id','engine','replicate')],pose_RMSD_A=compare(ca(path(x)),ca(path(y))),epitope_jaccard=len(a&b)/max(1,len(a|b)))
pairs=[compared(x,y) for j,x in enumerate(rows) for y in rows[j+1:]]
(r/'summary.json').write_text(json.dumps(rows,indent=2))
(r/'pose-comparisons.json').write_text(json.dumps(pairs,indent=2))
for z in rows:print(z['id'],z['engine'],z['replicate'],z['ipSAE']['10'],round(z['pose_RMSD_A'],2),next(v for k,v in z['glycosite_ND2_distances_A'] if k==182))
for z in pairs:
 if z['left'][0]==z['right'][0] and (z['left'][1]==z['right'][1]=='AF2' or z['left'][0]==sid and z['left'][1]!=z['right'][1]):print(z)
