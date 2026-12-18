from pathlib import Path
import json,os,subprocess,re
from Bio.SeqUtils.ProtParam import ProteinAnalysis
r=Path(__file__).resolve().parent;base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
bones=json.loads((r/'selected-backbones.json').read_text());assert bones,'No diverse beta backbone passed geometry screening'
proposals=[];selected=[]
def props(seq):
 a=ProteinAnalysis(seq);return {'GRAVY':a.gravy(),'pI':a.isoelectric_point(),'Cys':seq.count('C'),'NXS_NXT':any(seq[i]=='N' and seq[i+1]!='P' and seq[i+2] in 'ST' for i in range(len(seq)-2))}
for bone in bones:
 sid=bone['id'];d=Path(bone['input_pdb']).parent
 native=bone['sequence_native'];native_rec={'id':sid+'_native','backbone_id':sid,'sequence':native,'context':'RFD3_native','backbone':str(d/'input.pdb'),**props(native)}
 proposals.append(native_rec)
 if native_rec['Cys']==0 and native_rec['GRAVY']<=.5 and not native_rec['NXS_NXT']:selected.append(native_rec)
 for context,file in [('complex',d/'input.pdb'),('monomer',d/'binder.pdb')]:
  out=d/('mpnn-'+context);out.mkdir(exist_ok=True)
  cmd=[str(base/'opt/boltzgen-v6-env/bin/python'),str(base/'opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py'),'--pdb_path',str(file),'--pdb_path_chains','D','--out_folder',str(out),'--num_seq_per_target','8','--sampling_temp','0.1 0.2','--seed','1616','--batch_size','1','--use_soluble_model','--omit_AAs','C']
  (out/'command.json').write_text(json.dumps(cmd,indent=2))
  with (out/'run.log').open('w') as f:subprocess.run(cmd,env={**os.environ,'CUDA_VISIBLE_DEVICES':'0','OMP_NUM_THREADS':'4','MKL_NUM_THREADS':'4'},stdout=f,stderr=subprocess.STDOUT,check=True,timeout=900)
  lines=next((out/'seqs').glob('*.fa')).read_text().splitlines();pool=[]
  for i,line in enumerate(lines):
   if line.startswith('>T='):
    seq=lines[i+1].strip();assert len(seq)==80 and '/' not in seq
    temp=float(re.search(r'T=([0-9.]+)',line).group(1));score=float(re.search(r'(?:^|, )score=([0-9.]+)',line).group(1))
    rec={'backbone_id':sid,'sequence':seq,'context':context,'temperature':temp,'MPNN_score':score,'source_header':line,'backbone':str(d/'input.pdb'),**props(seq)}
    pool.append(rec);proposals.append(rec)
  for j,temp in enumerate([.1,.2],1):
   eligible=sorted([x for x in pool if x['temperature']==temp and x['GRAVY']<=.5 and not x['NXS_NXT']],key=lambda x:x['MPNN_score'])
   for x in eligible:
    if all(sum(a==b for a,b in zip(x['sequence'],y['sequence']))<76 for y in selected if y['backbone_id']==sid):
     selected.append({**x,'id':sid+('_c' if context=='complex' else '_m')+str(j)});break
 (r/'sequence-proposals.json').write_text(json.dumps(proposals,indent=2));(r/'fold-screen-selection.json').write_text(json.dumps(selected,indent=2))
 print(sid,'selected',sum(x['backbone_id']==sid for x in selected),flush=True)
assert selected
(r/'fold-screen.fasta').write_text(''.join('>'+x['id']+'\n'+x['sequence']+'\n' for x in selected))
(r/'sequence-design-complete.json').write_text(json.dumps({'backbones':len(bones),'proposals':len(proposals),'selected':len(selected)}))
