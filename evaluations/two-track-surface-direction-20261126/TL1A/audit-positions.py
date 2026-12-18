from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
w=Path(__file__).resolve().parent
old=w.parents[1]/'two-track-dual-glycan-20261126/TL1A/tail-contrast'
panel=json.loads((old/'panel.json').read_text())[0]
pid=panel['id']
parser=PDBParser(QUIET=True)
sasa=ShrakeRupley(n_points=100)
out=[]
def heavy(chain):return [a for a in chain.get_atoms() if a.element not in ('H','D')]
for seed in (72,73,74):
 path=old/'inference'/f'seed{seed}'/pid/'model.pdb'
 model=parser.get_structure('ref',path)[0]
 chain=model['D'].copy()
 target=np.array([a.coord for c in 'ABC' for a in heavy(model[c])])
 for atom in list(chain.get_atoms()):
  if atom.element in ('H','D'):atom.parent.detach_child(atom.id)
 sasa.compute(chain,level='R')
 eligible=[a for a in chain.get_atoms() if a.parent.resname in {'ALA','VAL','ILE','LEU','MET','PHE','TRP','TYR','PRO'}
             and a.element in ('C','S') and a.name not in ('CA','C','O','N') and a.sasa>=1]
 ds=cdist([a.coord for a in eligible],[a.coord for a in eligible])
 peaks={}
 for radius in (4,5,6):
  left=set(range(len(eligible)));patches=[]
  while left:
   seen={min(left)};left.difference_update(seen);todo=list(seen)
   while todo:
    ns=set(np.flatnonzero(ds[todo.pop()]<=radius))&left
    seen.update(ns);left.difference_update(ns);todo.extend(ns)
   patches.append((sum(float(eligible[k].sasa) for k in seen),sorted({int(eligible[k].parent.id[1]) for k in seen})))
  area,mem=max(patches)
  peaks[str(radius)]={'area_A2':area,'positions':mem}
 sites={}
 for i,r in enumerate(chain,1):
  assert r.id[1]==i
  side=[a for a in heavy(r) if a.name not in ('CA','N','C','O')]
  both=heavy(r)
  exposed=float(sum(a.sasa for a in side))
  ca_distance=cdist([r['CA'].coord],[j['CA'].coord for j in chain])[0]
  tertiary=sum(float(d)<8 and abs(i-j)>=5 for j,d in enumerate(ca_distance,1))
  sites[str(i)]={'residue':r.resname,'side_SASA_A2':exposed,'full_SASA_A2':float(r.sasa),
                'closest_to_target_A':float(cdist([a.coord for a in both],target).min()),'tertiary_CA_neighbors':tertiary}
 deletes={}
 for position in peaks['5']['positions']:
  by_radius={}
  for radius in (4,5,6):
   left={i for i,atom in enumerate(eligible) if atom.parent.id[1]!=position}
   data=[]
   while left:
    seen={min(left)};left.difference_update(seen);todo=list(seen)
    while todo:
     ns=set(np.flatnonzero(ds[todo.pop()]<=radius))&left
     seen.update(ns);left.difference_update(ns);todo.extend(ns)
    data.append(sum(float(eligible[k].sasa) for k in seen))
   by_radius[str(radius)]=peaks[str(radius)]['area_A2']-max(data,default=0.)
  deletes[str(position)]=by_radius
 out.append(dict(seed=seed,source=str(path),peaks=peaks,sites=sites,atom_group_deletion_proxies_A2=deletes))
protected=set(panel['motif_positions'])|{1,2,3,4,69,70,71,72}
pool=[]
for i in range(1,73):
 if i in protected:continue
 s=[x['sites'][str(i)] for x in out]
 target=min(x['closest_to_target_A'] for x in s)
 exposure=min(x['side_SASA_A2'] for x in s)
 membership=sum(i in x['peaks']['5']['positions'] for x in out)
 neighbors=max(x['tertiary_CA_neighbors'] for x in s)
 if target>=7 and exposure>=27 and membership>=2 and neighbors<=8 and s[0]['residue'] in {'ILE','LEU','VAL','MET','PHE','TYR','TRP'}:
  pool.append(dict(position=i,residue=s[0]['residue'],min_target_clearance_A=target,min_sidechain_SASA_A2=exposure,max_tertiary_neighbors=neighbors,patch_membership_count=membership))
pool.sort(key=lambda x:(-x['patch_membership_count'],-x['min_sidechain_SASA_A2'],x['position']))
report=dict(source_parent=pid,protected_position_rule='preserve prior two fixed motifs and first/last four residues; additional preservation gates require all directly / near-contact positions, and only consistently exposed high-area side chains at the patch',protected_positions=sorted(protected),select_rule='Minimum across seeds 72–74: 7 Å any heavy-atom clearance from target, at least 27 Å² sidechain SASA, largest atom patch membership in at least two 5 Å adjacency models, at most eight tertiary CA neighbors (over sequence gap ≥5), excludes proline and glycine or polar sites.',pool=pool,models=out)
(w/'position-audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(pool))
print([(x['seed'],{k:v['positions'] for k,v in x['peaks'].items()}) for x in out])
