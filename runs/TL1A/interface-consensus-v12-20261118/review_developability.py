from pathlib import Path
import json,time
import numpy as np
from Bio.PDB import PDBParser,ShrakeRupley
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A';prev=p/'evaluations/TL1A/developability-novelty-v11-20261118'
ids=['d20_v11_07','d20_v11_06','d20_v10_05','d20_v12_02','d20_v12_07']
seqs=json.loads((r/'sequences.json').read_text());parser=PDBParser(QUIET=True)
def wait_result(folder,models):
 deadline=time.monotonic()+3600
 while time.monotonic()<deadline:
  f=folder/'results.json'
  if f.exists() and all(any(x['model']==m for x in json.loads(f.read_text())) for m in models):return
  sf=folder/'status.json'
  if sf.exists() and json.loads(sf.read_text())['stage']=='failed':raise RuntimeError(str(folder))
  time.sleep(10)
 raise TimeoutError(str(folder))
def afdir(sid):return runs/('af2-interface-consensus-v12-20261118' if sid.startswith('d20_v12') else 'af2-standard-fulltarget-v11-20261118')/sid
surfaces=[]
for sid in ids:
 folder=afdir(sid);wait_result(folder,['model_1'])
 st=parser.get_structure('s',folder/'model_1.pdb')[0];chains=list(st);bind=chains[-1]
 assert [len(list(ch)) for ch in chains]==[180,180,180,80]
 assert ''.join(seq1(res.resname) for res in bind)==seqs[sid]
 sr=ShrakeRupley(n_points=200,probe_radius=1.4);sr.compute(st,level='R')
 bound=[res.sasa for res in bind];apo=bind.copy();sr.compute(apo,level='R')
 sasa=[res.sasa for res in apo];hydro=sum(res.sasa for res in apo if seq1(res.resname) in 'AVILMFWYC')
 ba=np.array([a.coord for a in bind.get_atoms() if a.element!='H']);ta=np.array([a.coord for ch in chains[:3] for a in ch.get_atoms() if a.element!='H'])
 distances=np.linalg.norm(ta[:,None]-ba[None,:],axis=-1)
 gly=[]
 for upos in [133,229]:
  values=[]
  for ch in chains[:3]:
   res=list(ch)[upos-72]
   assert res.resname=='ASN'
   values.append(float(np.linalg.norm(res['ND2'].coord[None,:]-ba,axis=-1).min()))
  gly.append({'uniprot_position':upos,'minimum_ND2_to_binder_heavy_A':min(values),'note':'Unglycosylated geometry only; not a glycan clash assessment.'})
 a=ProteinAnalysis(seqs[sid])
 surfaces.append({'id':sid,'source':str(folder/'model_1.pdb'),'pI':a.isoelectric_point(),'charge_pH7_4':a.charge_at_pH(7.4),'GRAVY':a.gravy(),'instability_proxy':a.instability_index(),'isolated_binder_SASA_A2':sum(sasa),'hydrophobic_residue_SASA_fraction':hydro/sum(sasa),'buried_binder_SASA_A2':sum(sasa)-sum(bound),'raw_min_interchain_heavy_A':float(distances.min()),'raw_heavy_pairs_under1_5A':int((distances<1.5).sum()),'glycosylation_proximity':gly})
(r/'developability-structure-review.json').write_text(json.dumps(surfaces,indent=2))
def ca(ch):return np.array([res['CA'].coord for res in ch],dtype=float)
def fit(x,y):
 xm=x.mean(0);ym=y.mean(0);u,_,v=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v;return rot,ym-xm@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=-1))))
monos=[]
for sid in ids:
 wait_result(afdir(sid),['model_1','model_3'])
 folder=(r if sid.startswith('d20_v12') else prev)/'monomer-validation'/sid
 wait_result(folder,['model_1','model_3'])
 for row in json.loads((folder/'results.json').read_text()):
  m=parser.get_structure('m',folder/(row['model']+'.pdb'))[0]
  a=ca(list(m)[0]);b=ca(list(parser.get_structure('b',afdir(sid)/(row['model']+'.pdb'))[0])[-1])
  rot,tr=fit(a,b);globalrms=rms(a@rot+tr,b)
  mask=np.r_[np.arange(51),np.arange(58,80)];rot,tr=fit(a[mask],b[mask])
  monos.append({**row,'all_CA_RMSD_to_fulltarget_bound_A':globalrms,'loop2_RMSD_after_nonloop_fit_A':rms(a[51:58]@rot+tr,b[51:58])})
(r/'monomer-review.json').write_text(json.dumps(monos,indent=2))
deadline=time.monotonic()+3600
while json.loads((r/'self-association-of3/status.json').read_text())['stage']!='complete':
 if time.monotonic()>deadline:raise TimeoutError('dimer jobs')
 time.sleep(10)
dimers=[]
for root in [prev/'self-association-of3',r/'self-association-of3']:
 for mf in root.glob('*.manifest.json'):
  sid=mf.name.replace('.manifest.json','')
  if sid not in ids:continue
  man=json.loads(mf.read_text())
  for sample in man['samples']:
   sm=json.loads((Path(man['output_dir'])/sample['summary']).read_text())
   dimers.append({'id':sid,'seed':sample['seed'],'iptm':sm['iptm'],'avg_plddt':sm['avg_plddt'],'scope':'Self-association proxy; no experimental monomericity claim'})
(r/'self-association-review.json').write_text(json.dumps(dimers,indent=2))
print('developability/monomer/dimer review complete',len(surfaces),len(monos),len(dimers),flush=True)
