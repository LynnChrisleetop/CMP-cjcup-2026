
import json,sys,subprocess,shutil
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser,MMCIFParser,PDBIO
from Bio.SeqUtils import seq1
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
selected=json.loads((r/'validation-selection.json').read_text())
audit=json.loads((r/'input-audit.json').read_text())
sites=audit['potential_glyco_sites']
raw=next((r.parents[2]/'targets/IL7RA/raw').rglob('3DI3.cif'))
raw_model=MMCIFParser(QUIET=True).get_structure('crystal',raw)[0]
sugar_pairs=[(49,'E'),(65,'D'),(151,'C')]
rad={'C':1.70,'O':1.52,'N':1.55,'S':1.80}

scorer=r/'esmfold2-complex/inputs/ipsae-pinned.py'
p=r.parent/'design-1-1-recheck-20261121/probe_N182.py'
proxy={'__file__':str(p)}
exec(compile(p.read_text().split('\nrows=[]',1)[0],'glyco-reference','exec'),proxy)
out=r/'interface-review';out.mkdir(exist_ok=True)
def score(id,engine,tag,path,pae,template,expected_seq):
 d=out/id/(engine+'_'+tag);d.mkdir(parents=True,exist_ok=True)
 parser=MMCIFParser(QUIET=True) if path.suffix=='.cif' else PDBParser(QUIET=True)
 m=parser.get_structure('x',path)[0]
 chains=list(m);assert [len(c) for c in chains]==[219,80],[(c.id,len(c)) for c in chains]
 t,b=chains
 assert ''.join(seq1(z.resname) for z in t)==(r/'official-target.fasta').read_text().splitlines()[1]
 assert ''.join(seq1(z.resname) for z in b)==expected_seq
 assert pae.shape==(299,299) and np.isfinite(pae).all()
 io=PDBIO();io.set_structure(m);io.save(str(d/'model.pdb'))
 (d/'confidence.json').write_text(json.dumps({'pae':pae.tolist()}))
 pred_chain=b.id
 scores={}
 for k in [10,15]:
  log=(d/f'ipSAE-{k}.log').open('w')
  subprocess.run([sys.executable,str(scorer),str(d/'confidence.json'),str(d/'model.pdb'),str(k),str(k)],check=True,stdout=log,stderr=subprocess.STDOUT)
  vals=[x.split() for x in (d/f'model_{k}_{k}.txt').read_text().splitlines()]
  scores[str(k)]=max(float(x[5]) for x in vals if len(x)>6 and x[4]=='max' and pred_chain in x[:2])
 bx=np.array([a.coord for z in b for a in z if a.element not in ('H','D')]);contacts=[];clashes=0;gly=[]
 for i,z in enumerate(t,21):
  ds=cdist(bx,[a.coord for a in z if a.element not in ('H','D')])
  if ds.min()<5:contacts.append(i)
  clashes+=int((ds<1.5).sum())
  if i in sites and 'ND2' in z:gly.append((i,float(np.linalg.norm(bx-z['ND2'].coord,axis=1).min())))
 ref=PDBParser(QUIET=True).get_structure('ref',template)[0]
 tr=next(c for c in ref if len(c)==219);br=next(c for c in ref if len(c)==80)
 x=np.array([z['CA'].coord for z in t])[16:209];y=np.array([z['CA'].coord for z in tr])[16:209]
 # Align after omitting 20 percent of the largest target residuals.
 def fit(x,y):
  xm=x.mean(0);ym=y.mean(0);u,_,v=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);a=u@d@v;return a,ym-xm@a
 rot,off=fit(x,y);ix=np.argsort(np.linalg.norm(x@rot+off-y,axis=1))[:154];rot,off=fit(x[ix],y[ix])
 bp=np.array([z['CA'].coord for z in b]);bref=np.array([z['CA'].coord for z in br])
 pose=float(np.sqrt(np.mean(np.sum((bp@rot+off-bref)**2,axis=1))))
 sugar_checks=[]
 binder_heavy=[a for z in b for a in z if a.element in rad]
 bx2=np.array([a.coord for a in binder_heavy])
 rb=np.array([rad[a.element] for a in binder_heavy])
 def frame(z):
  o=z['ND2'].coord;a=z['CG'].coord-o;a=a/np.linalg.norm(a)
  v=z['OD1'].coord-o;v=v-(v@a)*a;v=v/np.linalg.norm(v)
  return o,np.stack([a,v,np.cross(a,v)],axis=1)
 for i,chain in sugar_pairs:
  za=raw_model['B'][i-20];zb=list(t)[i-21]
  k,R0=frame(za);l,R1=frame(zb)
  aa=[a for z in raw_model[chain] if z.resname=='NAG' for a in z if a.element in rad]
  assert len(aa)>=20
  gx=(np.array([a.coord for a in aa])-k)@R0@R1.T+l
  dist=cdist(bx2,gx)
  overlap=rb[:,None]+np.array([rad[a.element] for a in aa])[None,:]-dist
  other=[a for z in t if z is not zb for a in z if a.element in rad]
  env=cdist(np.array([a.coord for a in other]),gx)
  to=np.array([rad[a.element] for a in other])[:,None]+np.array([rad[a.element] for a in aa])[None,:]-env
  sugar_checks.append(dict(site=i,min_binder_A=float(dist.min()),severe_overlap=int((overlap>.60).sum()),target_environment_overlap=int((to>.60).sum())))
 n182=list(t)[161]
 n,q=frame(n182)
 other=[a for z in t if z is not n182 for a in z if a.element in rad]
 n_screen=[]
 for oid,aa,xyz in proxy['lib']:
  ga=np.array([rad[a.element] for a in aa])
  for ang in [-30,-15,0,15,30]:
   theta=np.deg2rad(ang);c=np.cos(theta);s=np.sin(theta)
   rot=np.array([[1,0,0],[0,c,-s],[0,s,c]])
   qx=xyz@rot@q.T+n
   td=cdist(qx,[a.coord for a in other]);bd=cdist(qx,bx2)
   to=ga[:,None]+np.array([rad[a.element] for a in other])[None,:]-td
   bo=ga[:,None]+rb[None,:]-bd
   n_screen.append(dict(template=oid,angle_deg=ang,target_overlap=int((to>.60).sum()),binder_overlap=int((bo>.60).sum()),min_sep_A=float(bd.min())))
 return dict(id=id,engine=engine,replicate=tag,ipSAE=scores,contacts_uniprot=contacts,glycosite_ND2_distances_A=gly,heavy_clashes=clashes,pose_RMSD_A=pose,crystal_NAG2_fixed_graft=sugar_checks,N182_probe=n_screen)
rows=[]
for row in selected:
 sid=row['id'];ref=row['complex_design']
 af=r/'af2-complex'/sid
 for p in sorted(af.glob('model_*.npz')):
  with np.load(p) as z: rows.append(score(sid,'AF2',p.stem,p.with_suffix('.pdb'),z['pae_angstrom'],ref,row['sequence']))
 e=r/'esmfold2-complex/predictions'/sid
 if (e/'result.json').exists():
  with np.load(e/'confidence-native.npz') as z: rows.append(score(sid,'ESMFold2','seed42',e/'model.cif',z['pae_angstrom'],ref,row['sequence']))
 for seed in [43,44,45]:
  extra=r/'esmfold2-complex'/f'seed{seed}'/sid
  if not (extra/'result.json').exists():continue
  with np.load(extra/'confidence-native.npz') as z: rows.append(score(sid,'ESMFold2','seed'+str(seed),extra/'model.cif',z['pae_angstrom'],ref,row['sequence']))
 o=r/'of3-complex'/(sid+'.manifest.json')
 if o.exists():
  m=json.loads(o.read_text());d=Path(m['output_dir'])
  for s in m['samples']:
   c=json.loads((d/s['confidence']).read_text());a=json.loads((d/s['mapping']).read_text())
   token=[x['token_index'] for x in a['atoms'] if x['atom_name']=='CA'];assert len(token)==299 and len(set(token))==299
   cif=MMCIF2Dict(str(d/s['structure']))
   atoms=a['atoms']
   assert len(atoms)==len(cif['_atom_site.id'])
   coords=[]
   for i,v in enumerate(atoms):
    assert cif['_atom_site.label_atom_id'][i]==v['atom_name']
    assert cif['_atom_site.label_asym_id'][i]==v['chain_id']
    assert int(cif['_atom_site.label_seq_id'][i])==v['residue_number']
    x,y,z=[float(cif['_atom_site.'+k][i]) for k in ['Cartn_x','Cartn_y','Cartn_z']]
    an=(' '+v['atom_name']).ljust(4);rn=cif['_atom_site.label_comp_id'][i]
    coords.append(f"ATOM  {i+1:5d} {an} {rn:3s} {v['chain_id']}{v['residue_number']:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {v['element']:>2s}\n")
   pd=out/(sid+'_of3_'+str(s['seed'])+'.pdb');pd.write_text(''.join(coords)+'END\n')
   rows.append(score(sid,'OF3','seed'+str(s['seed']),pd,np.array(c['pae'])[np.ix_(token,token)],ref,row['sequence']))
(out/'summary.json').write_text(json.dumps(rows,indent=2))
print([(x['id'],x['engine'],x['replicate'],x['ipSAE']['10'],x['pose_RMSD_A'],min(x['glycosite_ND2_distances_A'],key=lambda a:a[1],default=None)) for x in rows])
