
from pathlib import Path
import json,gzip,copy,re,itertools,numpy as np,pydssp
from Bio.PDB import PDBParser,MMCIFParser,PDBIO,Select,ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True)
parents={x['backbone_id']:x for x in json.loads((r/'parents-v2.json').read_text())}
def ca(m,chain):return np.array([res['CA'].coord for res in m[chain]])
def fit(a,b):
 am=a.mean(0);bm=b.mean(0);u,_,v=np.linalg.svd((a-am).T@(b-bm));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v;return rot,bm-am@rot
def rms(a,b):return float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1))))
def burial(st):
 q=copy.deepcopy(st);ShrakeRupley(n_points=100).compute(q,level='R');complex_sasa=sum(z.sasa for z in q[0]['D'])
 for ch in list(q[0]):
  if ch.id!='D':q[0].detach_child(ch.id)
 ShrakeRupley(n_points=100).compute(q,level='R');free=sum(z.sasa for z in q[0]['D'])
 return float(free-complex_sasa)
parent_burial={}
for bid,p in parents.items():parent_burial[bid]=burial(parser.get_structure('p',p['input_pdb']))
rows=[]
for k,path in enumerate(sorted(r.glob('remodel2-seed*/*.cif.gz')),1):
 bid=re.search(r'(v17_bb\d+)_p(5|10)',path.name).group(1);noise=int(re.search(r'_p(5|10)_',path.name).group(1));p=parents[bid];ref=parser.get_structure('p',p['input_pdb'])[0]
 with gzip.open(path,'rt') as f:st=MMCIFParser(QUIET=True).get_structure('x',f)
 m=st[0];assert [(c.id,len(c)) for c in m]==[('A',164),('B',164),('C',164),('D',80)]
 seq=''.join(seq1(z.resname) for z in m['D']);fixed=np.array(p['fixed_positions'])-1;mutable=np.array(p['remodel_positions'])-1
 assert all(seq[i]==p['sequence'][i] for i in fixed)
 assert all(''.join(seq1(z.resname) for z in m[c])==''.join(seq1(z.resname) for z in ref[c]) for c in 'ABC')
 tc=np.concatenate([ca(m,c) for c in 'ABC']);rc=np.concatenate([ca(ref,c) for c in 'ABC'])
 rot,t=fit(tc,rc);trms=rms(tc@rot+t,rc);xyz=ca(m,'D');core=rms((xyz@rot+t)[fixed],ca(ref,'D')[fixed]);changed=rms((xyz@rot+t)[mutable],ca(ref,'D')[mutable])
 bb=np.array([[z[a].coord for a in ['N','CA','C','O']] for z in m['D']]);ss=''.join(pydssp.assign(bb,out_type='c3').tolist())
 steps=np.linalg.norm(xyz[1:]-xyz[:-1],axis=1);cn=np.array([np.linalg.norm(a['C'].coord-b['N'].coord) for a,b in zip(list(m['D']),list(m['D'])[1:])])
 targetbb=np.array([z[a].coord for c in 'ABC' for z in m[c] for a in ['N','CA','C','O']]);mind=float(cdist(bb.reshape(-1,3),targetbb).min())
 bh=np.array([a.coord for z in m['D'] for a in z if a.element not in ['H','D']]);ep=set()
 for c in 'ABC':
  for i,z in enumerate(m[c],88):
   heavy=np.array([a.coord for a in z if a.element not in ['H','D']])
   if cdist(bh,heavy).min()<5:ep.add(i)
 gly=np.array([z['ND2'].coord for c in 'ABC' for i,z in enumerate(m[c],88) if i in [133,229] and 'ND2' in z])
 loop=np.array([z['CA'].coord for c in 'ABC' for i,z in enumerate(m[c],88) if 163<=i<=170])
 gd=float(cdist(bh,gly).min());ld=float(cdist(bh,loop).min());area=burial(st);ratio=area/parent_burial[bid]
 anchors={i+87 for i in p['hotspot_residues']};reasons=[]
 for condition,reason in [(trms>=.1,'target moved'),(core>=.15,'fixed core moved'),(changed<.25,'insufficient remodeling'),(ss.count('E')<24 or ss.count('E')<=ss.count('H'),'beta topology lost'),(mind<1.8,'backbone clash'),(steps.min()<3.4 or steps.max()>4.2,'CA chain geometry'),(cn.min()<1.1 or cn.max()>1.6,'peptide continuity'),(len(ep&anchors)<2,'anchor contacts lost'),(gd<8 or ld<8,'glycosite/uncertain-loop proximity'),(ratio<.9,'binder burial loss >10%')]:
  if condition:reasons.append(reason)
 sid=f'v19r2_bb{k:02d}';dest=r/'backbones'/sid;dest.mkdir(parents=True,exist_ok=True)
 io=PDBIO();io.set_structure(st);io.save(str(dest/'input.pdb'))
 class Binder(Select):
  def accept_chain(self,ch):return ch.id=='D'
 io.save(str(dest/'binder.pdb'),Binder())
 row={'id':sid,'parent_backbone':bid,'parent_id':p['id'],'condition':p['geometry_condition'],'source':str(path),'partial_noise_A':noise,'sequence_native':seq,'fixed_positions':p['fixed_positions'],'remodel_positions':p['remodel_positions'],'beta_residues':ss.count('E'),'helix_residues':ss.count('H'),'secondary_structure':ss,'target_CA_RMSD_A':trms,'fixed_core_CA_RMSD_A':core,'remodel_CA_RMSD_A':changed,'minimum_interchain_backbone_distance_A':mind,'CA_step_range_A':[float(steps.min()),float(steps.max())],'peptide_CN_range_A':[float(cn.min()),float(cn.max())],'minimum_glycosite_ND2_A':gd,'minimum_uncertain_loop_CA_A':ld,'epitope_UniProt_5A':sorted(ep),'binder_buried_SASA_A2':area,'parent_binder_buried_SASA_A2':parent_burial[bid],'burial_ratio':ratio,'geometry_pass':not reasons,'rejection_reasons':reasons,'input_pdb':str(dest/'input.pdb')}
 rows.append(row);(dest/'geometry.json').write_text(json.dumps(row,indent=2))
 (r/'geometry-summary.json').write_text(json.dumps(rows,indent=2));print(sid,bid,'pass',not reasons,'burial ratio',round(ratio,2),'change',round(changed,2),reasons,flush=True)
selected=[]
for bid in parents:
 pool=[x for x in rows if x['parent_backbone']==bid and x['geometry_pass']]
 pool.sort(key=lambda x:(x['burial_ratio'],x['remodel_CA_RMSD_A']),reverse=True)
 selected.extend(pool[:1])
(r/'selected-backbones.json').write_text(json.dumps(selected,indent=2));print('selected',len(selected),flush=True)
