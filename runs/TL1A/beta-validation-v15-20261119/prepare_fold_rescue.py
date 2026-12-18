
from pathlib import Path
import json,subprocess,os,re
from Bio.PDB import PDBParser,PDBIO,Select
from Bio.SeqUtils.ProtParam import ProteinAnalysis
r=Path(__file__).resolve().parent;plan=json.loads((r/'plan.json').read_text());root=r/'fold-rescue';root.mkdir(exist_ok=True)
source=Path(plan['new_candidates'][0]['backbone'])
class Binder(Select):
 def accept_chain(self,c):return c.id=='D'
st=PDBParser(QUIET=True).get_structure('x',str(source));io=PDBIO();io.set_structure(st);io.save(str(root/'binder.pdb'),Binder())
tool='/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py'
python='/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/boltzgen-v6-env/bin/python'
env={**os.environ,'CUDA_VISIBLE_DEVICES':'','OMP_NUM_THREADS':'4','MKL_NUM_THREADS':'4'}
allrows=[]
for context,pdb in [('complex',source),('monomer',root/'binder.pdb')]:
 out=root/context;out.mkdir(exist_ok=True)
 cmd=[python,tool,'--pdb_path',str(pdb),'--pdb_path_chains','D','--out_folder',str(out),'--num_seq_per_target','16','--sampling_temp','0.1 0.2','--seed','115','--batch_size','1','--use_soluble_model','--omit_AAs','C']
 (out/'command.json').write_text(json.dumps(cmd))
 with (out/'run.log').open('w') as log:subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
 fasta=next((out/'seqs').glob('*.fa'));lines=fasta.read_text().splitlines()
 for i,line in enumerate(lines):
  if not line.startswith('>T='):continue
  seq=lines[i+1].strip();assert len(seq)==80 and 'C' not in seq
  score=float(re.search(r'\bscore=([0-9.]+)',line).group(1));temp=float(re.search(r'T=([0-9.]+)',line).group(1))
  prop=ProteinAnalysis(seq)
  allrows.append({'context':context,'temperature':temp,'score':score,'sequence':seq,'GRAVY':prop.gravy(),'pI':prop.isoelectric_point(),'source_header':line})
selected=[];seen=set(plan['sequences'].values())
for context in ['monomer','complex']:
 for temp in [0.1,0.2]:
  pool=sorted([x for x in allrows if x['context']==context and x['temperature']==temp],key=lambda x:x['score']);chosen=0
  for x in pool:
   s=x['sequence']
   if s in seen or x['GRAVY']>0.5:continue
   if any(sum(a==b for a,b in zip(s,y['sequence']))>72 for y in selected):continue
   selected.append({**x,'id':f'v15_rescue_{len(selected)+1:02d}','backbone':str(source)});seen.add(s);chosen+=1
   if chosen==2:break
assert len(selected)>=4
(root/'all-proposals.json').write_text(json.dumps(allrows,indent=2));(root/'selected.json').write_text(json.dumps(selected,indent=2))
(root/'README.md').write_text('新表位原骨架序列恢复试验。比较单体与复合物条件的 SolubleMPNN 序列；排除游离 Cys、分层按分数与多样性选取。先做无模板单体 AF2 折叠，不能把 MPNN 分数视为结合或稳定性证据。')
print('proposals',len(allrows),'selected',len(selected),flush=True)
