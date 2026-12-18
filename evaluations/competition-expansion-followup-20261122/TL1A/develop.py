from pathlib import Path
import json,re,csv,math,collections,copy,datetime
import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.PDB import PDBParser,ShrakeRupley,Structure,Model
from scipy.spatial import cKDTree
r=Path(__file__).resolve().parent;p=r.parents[2];af=r.parent/'esmfold2-calibration-20261120/predictions'
seqs=json.loads((r/'sequences.json').read_text());seqs['alt80_design_3_0']=json.loads(Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-panel-20261122/TL1A/inputs/sequences.json').read_text())['alt80_design_3_0'];rows=[];resout={}
hydro=set('AVILMFWYC');standard=set('ACDEFGHIKLMNPQRSTVWY')
def get_sasa(model):
 sr=ShrakeRupley(probe_radius=1.4,n_points=200);sr.compute(model,level='A')
 return np.array([sum(a.sasa for a in res if a.element!='H') for res in list(model.get_chains())[-1]])
def maxrun(seq,allowed):
 best=cur=0
 for aa in seq:
  cur=cur+1 if aa in allowed else 0;best=max(best,cur)
 return best
for sid,seq in seqs.items():
 analysis=ProteinAnalysis(seq);freq=collections.Counter(seq);entropy=-sum(n/len(seq)*math.log2(n/len(seq)) for n in freq.values())
 model=PDBParser(QUIET=True).get_structure(sid,Path({'alt80_L78N': '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-expansion-20261122/TL1A/seed46/alt80_L78N/model.pdb', 'alt80_R60K': '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-expansion-20261122/TL1A/seed46/alt80_R60K/model.pdb', 'alt80_L78Q': '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-expansion-20261122/TL1A/seed46/alt80_L78Q/model.pdb', 'alt80_R60K_L78Q': '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-iteration-20261122/TL1A/seed46/alt80_R60K_L78Q/model.pdb', 'alt80_design_3_0': '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-panel-20261122/TL1A/seed46/alt80_design_3_0/model.pdb'}[sid]))[0]
 chains=list(model);assert [len(c) for c in chains]==[180,180,180,80];binder=chains[-1]
 complex_sasa=get_sasa(model)
 isolated=Model.Model(0);isolated.add(copy.deepcopy(binder));apo_sasa=get_sasa(isolated)
 ca=np.array([res['CA'].coord for res in binder]);rg=float(np.sqrt(np.mean(np.sum((ca-ca.mean(0))**2,axis=1))))
 hyd_sasa=float(sum(apo_sasa[i] for i,aa in enumerate(seq) if aa in hydro))
 surface_pos=[i for i,aa in enumerate(seq) if aa in hydro and apo_sasa[i]>20]
 patches=[]
 for i in surface_pos:
  near=[j for j in surface_pos if np.linalg.norm(ca[i]-ca[j])<8]
  patches.append((sum(apo_sasa[j] for j in near),i+1,[j+1 for j in near]))
 patch=max(patches,default=(0,None,[]))
 profile=[]
 for i,aa in enumerate(seq):
  profile.append({'position':i+1,'residue':aa,'isolated_SASA_A2':float(apo_sasa[i]),'complex_SASA_A2':float(complex_sasa[i]),'buried_on_binding_A2':float(apo_sasa[i]-complex_sasa[i])})
 resout[sid]=profile
 windows=[]
 for i in range(len(seq)-10):
  w=seq[i:i+11];windows.append({'start':i+1,'end':i+11,'formal_KR_minus_DE':sum(aa in 'KR' for aa in w)-sum(aa in 'DE' for aa in w)})
 row={'id':sid,'length':len(seq),'standard_AA_only':set(seq)<=standard,'mass_Da':analysis.molecular_weight(),'pI':analysis.isoelectric_point(),'charge_pH7_4':analysis.charge_at_pH(7.4),'GRAVY':analysis.gravy(),'instability_index_proxy':analysis.instability_index(),'sequence_entropy_bits':entropy,'EK_fraction':(freq['E']+freq['K'])/len(seq),'max_hydrophobic_run':maxrun(seq,hydro),'N_glyco_sequons_1based':[m.start()+1 for m in re.finditer(r'(?=(N[^P][ST]))',seq)],'NG_NS_deamidation_motifs_1based':[m.start()+1 for m in re.finditer(r'(?=(N[GS]))',seq)],'DG_DP_isomerization_or_cleavage_motifs_1based':[m.start()+1 for m in re.finditer(r'(?=(D[GP]))',seq)],'Cys_count':freq['C'],'Met_count':freq['M'],'Trp_count':freq['W'],'His_tag_run':maxrun(seq,set('H')),'isolated_SASA_A2':float(apo_sasa.sum()),'hydrophobic_residue_SASA_A2':hyd_sasa,'hydrophobic_SASA_fraction':hyd_sasa/float(apo_sasa.sum()),'binder_buried_SASA_A2':float(np.sum(apo_sasa-complex_sasa)),'CA_radius_gyration_A':rg,'local_hydrophobic_patch_SASA_A2':float(patch[0]),'patch_center_position':patch[1],'patch_positions':patch[2],'most_basic_11aa':max(windows,key=lambda x:x['formal_KR_minus_DE']),'most_acidic_11aa':min(windows,key=lambda x:x['formal_KR_minus_DE']),'limits':'Sequence/structure proxies only. Instability index is not a measured Tm; SASA patch is an internal descriptive metric, not validated aggregation or BVP/AC-SINS prediction.'}
 rows.append(row);print(sid,'pI',round(row['pI'],2),'hydroSASAfrac',round(row['hydrophobic_SASA_fraction'],3),'buried',round(row['binder_buried_SASA_A2'],1),flush=True)
(r/'developability.json').write_text(json.dumps({'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'method':'Biopython ProtParam and Shrake-Rupley SASA, 1.4 A probe, 200 points; ESMFold2 seed46; isolated binder vs original complex','rows':rows},indent=2))
(r/'surface-residue-profiles.json').write_text(json.dumps(resout,indent=2))
fields=[k for k,v in rows[0].items() if not isinstance(v,(dict,list))]
with (r/'developability.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
# Exact within-project differences are separate from external novelty.
pairs=[]
for i,(a,sa) in enumerate(seqs.items()):
 for b,sb in list(seqs.items())[i+1:]:
  if len(sa)==len(sb):pairs.append({'a':a,'b':b,'identity_ungapped':sum(x==y for x,y in zip(sa,sb))/len(sa),'different_positions':[i+1 for i,(x,y) in enumerate(zip(sa,sb)) if x!=y]})
(r/'internal-sequence-diversity.json').write_text(json.dumps(pairs,indent=2))
