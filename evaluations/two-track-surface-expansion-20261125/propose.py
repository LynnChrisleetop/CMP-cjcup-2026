from pathlib import Path
from Bio.PDB import PDBParser,PDBIO,SASA
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
import csv,json,re,subprocess,os
p=Path.cwd();w=p/'evaluations/two-track-surface-expansion-20261125';w.mkdir(exist_ok=True)
tool=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14')
reg={r['sequence'] for r in csv.DictReader((p/'registry/candidates.tsv').open(),delimiter='\t')}
for target,sub,cid in [('TL1A','tl1a-prospective-20261123','tl_prospective_fixed_2'),('IL7RA','il7ra-holdout-20261125','il7_long_design_7_1')]:
 d=w/target;d.mkdir(exist_ok=True)
 paths=[p/'evaluations'/sub/f'seed{seed}'/cid/'model.pdb' for seed in (46,54,55)]
 if not paths[0].exists():
  source=p/'evaluations/competition-ipsae-min-audit-20261123/all-evaluations.tsv'
  r=next(x for x in csv.DictReader(source.open(),delimiter='\t') if x['id']==cid and x['seed']=='46')
  paths[0]=(p/r['source']).with_name('model.pdb')
 scores=[]
 for path in paths:
  m=PDBParser(QUIET=True).get_structure(cid,path)[0];b=m['D'].copy()
  SASA.ShrakeRupley(n_points=100).compute(b,level='R')
  tx=[x.coord for c in m if c.id!='D' for x in c.get_atoms() if x.element!='H']
  scores.append([(seq1(r.resname),r.sasa,float(cdist([a.coord for a in r if a.element!='H'],tx).min())) for r in b])
 scored=[]
 for k,z in enumerate(zip(*scores),1):
  if len({x[0] for x in z})==1 and z[0][0] in 'AVILMFWY' and min(x[1] for x in z)>=30 and min(x[2] for x in z)>=8:
   scored.append((min(x[1] for x in z),k))
 sites=sorted(k for _,k in sorted(scored,reverse=True)[:6])
 assert sites,(target,'no conserved exposed sites')
 model=PDBParser(QUIET=True).get_structure(cid,paths[-1])
 io=PDBIO();io.set_structure(model);f=d/'parent.pdb';io.save(str(f))
 chains={c.id:([i for i in range(1,len(c)+1) if i not in sites] if c.id=='D' else []) for c in model[0]}
 (d/'fixed.jsonl').write_text(json.dumps({'parent':chains})+'\n')
 (d/'plan.json').write_text(json.dumps(dict(target=target,parent=cid,mutable_sites=sites,baseline_structures=[str(x) for x in paths],interface_min_distance_A=8,minimum_residue_SASA_A2=30),indent=2))
 cmd=[str(tool/'modern-reuse-env/bin/python'),'-u',str(tool/'ProteinMPNN/protein_mpnn_run.py'),'--pdb_path',str(f),'--pdb_path_chains','D','--fixed_positions_jsonl',str(d/'fixed.jsonl'),'--out_folder',str(d/'out'),'--num_seq_per_target','32','--sampling_temp','0.15 0.25','--batch_size','4','--use_soluble_model','--model_name','v_48_020','--omit_AAs','C','--seed','57']
 with (d/'mpnn.log').open('w') as log:
  q=subprocess.Popen(cmd,cwd=d,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4'),stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
 (d/'worker.pid').write_text(str(q.pid));print(target,sites,q.pid)
