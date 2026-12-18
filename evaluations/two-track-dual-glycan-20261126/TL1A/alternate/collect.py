from pathlib import Path
import csv,hashlib,itertools,json,re
import numpy as np
from Bio.PDB import PDBParser,MMCIFParser,PDBIO
from Bio.PDB import Model
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
w=Path(__file__).resolve().parent
plan=json.loads((w/'geometry-plan.json').read_text())
target=PDBParser(QUIET=True).get_structure('reference',w/'target.pdb')[0]
old=PDBParser(QUIET=True).get_structure('ref',Path(plan['target_source']))[0]
cif=MMCIFParser(QUIET=True)
def aa(ch):return ''.join(seq1(r.resname) for r in ch)
def ca(ch):return np.array([r['CA'].coord for r in ch])
def fit(x,y):
 a=x.mean(0);b=y.mean(0);u,_,vt=np.linalg.svd((x-a).T@(y-b))
 s=np.eye(3);s[2,2]=np.linalg.det(u@vt);rot=u@s@vt
 return rot,b-a@rot
def rms(x,y): return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
def heavy(chain,bb=False):return [a for r in chain for a in r if a.element not in ('H','D') and (not bb or a.name in ('N','CA','C','O'))]
known={r['sequence'] for r in csv.DictReader((w.parents[3]/'registry/candidates.tsv').open(),delimiter='\t')}
plans=[];results=[]
files=sorted((w/'outputs/intermediate_designs_inverse_folded').glob('*.cif'))
assert len(files)==4,files
previous=np.concatenate([[min(cdist([r['CA'].coord],[a.coord for a in heavy(old['D'])])[0])<=8 for r in old[ch]] for ch in 'ABC']).reshape(3,180)
families=[]
all_rows=[]
for f in files:
 inp=cif.get_structure('design',f)[0]
 binders=[c for c in inp if len(c)==80]; targets=[c for c in inp if len(c)==180]
 assert len(binders)==1 and len(targets)==3
 assert all(aa(c)==aa(target['A']) for c in targets)
 opts=[]
 for ordered in itertools.permutations(targets):
  x=np.concatenate([ca(c) for c in ordered]);y=np.concatenate([ca(target[c]) for c in 'ABC'])
  u,v=fit(x,y);opts.append((rms(x@u+v,y),u,v,ordered))
 q,u,v,ordered=min(opts,key=lambda x:(round(x[0],4),0 if ''.join(c.id for c in x[3])=='ABC' else 1))
 b=binders[0].copy();b.id='D'
 for atom in b.get_atoms():atom.coord=atom.coord@u+v
 coords=np.array([a.coord for a in heavy(b,True)])
 contacts={ch:set() for ch in 'ABC'};clashes=0
 for ch in 'ABC':
  atoms=heavy(target[ch]); ds=cdist([a.coord for a in atoms],coords)
  clashes+=int((ds<1.5).sum())
  contacts[ch]={atoms[i].parent.id[1] for i in np.where(ds.min(axis=1)<5)[0]}
 patch=max(len(contacts[ch]&set(plan['anchors'])) for ch in 'ABC')
 primary=max('ABC',key=lambda ch:(len(contacts[ch]&set(plan['anchors'])),len(contacts[ch])))
 supporting=len(contacts[primary])
 neighbor=max(len(c) for k,c in contacts.items() if k!=primary)
 rotation,translation=fit(ca(b),ca(old['D']))
 fold_rmsd=rms(ca(b)@rotation+translation,ca(old['D']))
 union={(ch,i) for ch in 'ABC' for i in contacts[ch]}
 old_contacts={(ch,i+1) for j,ch in enumerate('ABC') for i,vv in enumerate(previous[j]) if vv}
 jacs=[]
 for perm in itertools.permutations('ABC'):
  mapped={(perm['ABC'.index(ch)],i) for ch,i in union}
  jacs.append(len(mapped&old_contacts)/max(1,len(mapped|old_contacts)))
 jd=max(jacs)
 distance=min(cdist(coords,[list(target[ch])[j-1]['ND2'].coord for ch in 'ABC' for j in (62,158)]).ravel())
 tag=float(cdist(coords,[next(iter(target[ch]))['N'].coord for ch in 'ABC']).min())
 br=list(b)
 cn=float(max(np.linalg.norm(x['C'].coord-y['N'].coord) for x,y in zip(br,br[1:])))
 seq=aa(b)
 reasons=[]
 if q>2.0:reasons.append('target_fit')
 if clashes:reasons.append('hard_overlap')
 if patch<2 or supporting<5:reasons.append('insufficient_new_patch')
 if supporting<2*neighbor:reasons.append('not_primary_protomer_geometry')
 if jd>.3:reasons.append('existing_footprint')
 if distance<5:reasons.append('potential_glycan_attachment')
 if tag<8:reasons.append('N_terminal_tag_proximity')
 if cn>1.8:reasons.append('backbone_discontinuity')
 if seq in known or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{80}',seq) or re.search('N[^P][ST]|C',seq):reasons.append('sequence_gate')
 cid='tl_singleface72_'+f.stem
 out=w/f'{cid}.pdb'
 m=Model.Model(0)
 for ch in 'ABC': m.add(target[ch].copy())
 m.add(b)
 io=PDBIO();io.set_structure(m);io.save(str(out))
 row=dict(id=cid,backbone=f.stem.rsplit('_',1)[0],source=str(out),source_model=str(out),raw_model=str(f),sequence=seq,priority=[-patch,-supporting,jd],primary_chain=primary,sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),binder_chain='D',parent='tl_prospective_fixed_2',target_output_to_canonical={x:x for x in 'ABC'},own_design=True,geometry_pass=not reasons,rejection_reasons=reasons,stage='alternate_single_protomer_geometry')
 if not reasons:
  if any(row['backbone']==k for k in families):row['role']='same_backbone_alternate'
  else:families.append(row['backbone']);plans.append(row)
 results.append(dict(id=cid,source=str(f),target_fit_A=q,anchor_hits=patch,primary_chain=primary,positionwise_fold_CA_RMSD_A=fold_rmsd,contact_counts={x:len(y) for x,y in contacts.items()},hard_overlaps=clashes,max_old_footprint_Jaccard=jd,glycan_attachment_min_A=float(distance),tag_min_A=tag,geometry_pass=not reasons,rejection_reasons=reasons))
 known.add(seq)
 all_rows.append(row)
for name,x in [('geometry.json',results),('ledger-proposals.json',all_rows),('panel.json',sorted(plans,key=lambda x:(x['priority'],x['id']))[:1]),('stage-counts.json',dict(generated=len(files),geometry_pass=sum(x['geometry_pass'] for x in results),geometry_families=len(plans),selected=min(len(plans),1)))]:
 (w/name).write_text(json.dumps(x,indent=2)+'\n')
