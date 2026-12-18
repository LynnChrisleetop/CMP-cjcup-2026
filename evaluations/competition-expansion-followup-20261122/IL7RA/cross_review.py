from pathlib import Path
import json,subprocess,sys
from Bio.PDB import PDBParser,PDBIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
import numpy as np
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
sid=sys.argv[1] if len(sys.argv)>1 else 'il7_long_design_7_1'
post='' if sid=='il7_long_design_7_1' else '-second'
length=next(x['length'] for x in json.loads((r/'selected.json').read_text()) if x['id']==sid)
o=r/('of3'+post)
scorer=r/'fold'/sid/'inputs/ipsae-pinned.py'
q=r/('cross-review'+post);q.mkdir(exist_ok=True)
out=[]
reference=PDBParser(QUIET=True).get_structure('ref',r/'fold'/sid/'seed46'/sid/'model.pdb')[0]
ref_chain=list(reference)
ref47=list(PDBParser(QUIET=True).get_structure('ref47',r/'fold'/sid/'seed47'/sid/'model.pdb')[0])
def fit(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((x-a).T@(y-b));d=np.eye(3);d[2,2]=np.linalg.det(u@v);g=u@d@v
 return g,b-a@g
def compare(chains,ref_chain=ref_chain):
 coords=lambda chain:np.array([z['CA'].coord for z in chain])
 x,y=map(coords,chains);a,b=map(coords,ref_chain)
 ix=np.arange(10,210);g,t=fit(x[ix],a[ix]);ix=ix[np.argsort(np.linalg.norm(x[ix]@g+t-a[ix],axis=1))[:160]];g,t=fit(x[ix],a[ix])
 return float(np.sqrt(np.sum((y@g+t-b)**2,axis=1).mean()))

def score(engine,tag,original,pae):
 dest=q/engine/tag;dest.mkdir(parents=True,exist_ok=True)
 parser=PDBParser(QUIET=True)
 m=parser.get_structure('x',original)[0]
 assert [len(c) for c in m]==[219,length]
 b=list(m)[1];p=dest/'model.pdb';io=PDBIO();io.set_structure(m);io.save(str(p))
 c=dest/'confidence.json';c.write_text(json.dumps({'pae':pae.tolist()}))
 subprocess.run([sys.executable,str(scorer),str(c),str(p),'10','10'],check=True,stdout=subprocess.DEVNULL)
 lines=[l.split() for l in (dest/'model_10_10.txt').read_text().splitlines()]
 values=[float(l[5]) for l in lines if len(l)>6 and l[4]=='max' and b.id in l[:2]]
 x=[a.coord for a in b.get_atoms() if a.element not in ('H','D')]
 t=[z for z in list(m)[0]]
 out.append(dict(engine=engine,tag=tag,ipSAE10=max(values),pose_vs_esm46_A=compare(list(m)),pose_vs_esm47_A=compare(list(m),ref47),Cterm_CA_to_binder_A=float(cdist(x,[t[-1]['CA'].coord]).min()),N182=float(cdist(x,[t[161]['ND2'].coord]).min()),epitope=[j+21 for j,z in enumerate(t) if cdist(x,[a.coord for a in z if a.element not in ('H','D')]).min()<5]))
f=o/(sid+'.manifest.json')
if f.exists():
 m=json.loads(f.read_text());folder=Path(m['output_dir'])
 for s in m['samples']:
  a=json.loads((folder/s['mapping']).read_text())
  k=[v['token_index'] for v in a['atoms'] if v['atom_name']=='CA']
  assert len(k)==len(set(k))==219+length
  c=json.loads((folder/s['confidence']).read_text())
  cif=MMCIF2Dict(str(folder/s['structure']))
  assert len(a['atoms'])==len(cif['_atom_site.id'])
  ls=[]
  for j,v in enumerate(a['atoms']):
   assert cif['_atom_site.label_atom_id'][j]==v['atom_name'] and cif['_atom_site.label_asym_id'][j]==v['chain_id']
   rn=cif['_atom_site.label_comp_id'][j];xyz=[float(cif['_atom_site.'+x][j]) for x in ('Cartn_x','Cartn_y','Cartn_z')]
   atom=(' '+v['atom_name']).ljust(4)
   ls.append(f"ATOM  {j+1:5d} {atom} {rn:3s} {v['chain_id']}{v['residue_number']:4d}    "+''.join(f'{x:8.3f}' for x in xyz)+f"  1.00  0.00          {v['element']:>2s}")
  f0=q/f"of3-{s['seed']}.pdb";f0.write_text('\n'.join(ls)+'\nEND\n')
  score('OF3',str(s['seed']),f0,np.array(c['pae'])[np.ix_(k,k)])
a=r/('af2'+post)/sid
if (a/'results.json').exists():
 for x in json.loads((a/'results.json').read_text()):
  t=x['model']
  with np.load(a/(t+'.npz')) as z:score('AF2',t,a/(t+'.pdb'),z['pae_angstrom'])
(q/'summary.json').write_text(json.dumps(out,indent=2))
for x in out:print(x)
