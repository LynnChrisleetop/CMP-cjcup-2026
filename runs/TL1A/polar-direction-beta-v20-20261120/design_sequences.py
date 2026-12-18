
from pathlib import Path
import json,subprocess,os,re
from Bio.SeqUtils.ProtParam import ProteinAnalysis
r=Path(__file__).resolve().parent;base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
bones=json.loads((r/'selected-backbones.json').read_text());assert bones
proposals=[];selected=[]
def props(s):
 a=ProteinAnalysis(s);return {'GRAVY':a.gravy(),'pI':a.isoelectric_point(),'Cys':s.count('C'),'NXS_NXT':any(s[i]=='N' and s[i+1]!='P' and s[i+2] in 'ST' for i in range(78))}
for bone in bones:
 d=Path(bone['input_pdb']).parent;out=d/'mpnn';out.mkdir(exist_ok=True)
 fixed={'input':{'A':list(range(1,165)),'B':list(range(1,165)),'C':list(range(1,165)),'D':sorted(set(bone['fixed_positions'])|set(bone['locked_polar_partner_positions']))}}
 (out/'fixed_positions.jsonl').write_text(json.dumps(fixed)+'\n')
 cmd=[str(base/'opt/boltzgen-v6-env/bin/python'),str(base/'opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py'),'--pdb_path',bone['input_pdb'],'--pdb_path_chains','D','--out_folder',str(out),'--num_seq_per_target','8','--sampling_temp','0.1 0.2','--seed','1919','--batch_size','1','--use_soluble_model','--omit_AAs','C','--fixed_positions_jsonl',str(out/'fixed_positions.jsonl')]
 (out/'command.json').write_text(json.dumps(cmd,indent=2))
 with (out/'run.log').open('w') as f:subprocess.run(cmd,env={**os.environ,'CUDA_VISIBLE_DEVICES':'0','OMP_NUM_THREADS':'4'},stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1200)
 common={'backbone_id':bone['id'],'parent_backbone':bone['parent_backbone'],'backbone':bone['input_pdb'],'geometry_condition':bone['condition'],'fixed_positions':bone['fixed_positions'],'remodel_positions':bone['remodel_positions'],'burial_ratio':bone['burial_ratio'],'case_id':bone['case_id'],'requested_polar_sites':bone['requested_polar_sites'],'locked_polar_partner_positions':bone['locked_polar_partner_positions'],'mpnn_fixed_positions':sorted(set(bone['fixed_positions'])|set(bone['locked_polar_partner_positions']))}
 native={**common,'id':bone['id']+'_native','context':'RFD3_native','sequence':bone['sequence_native'],**props(bone['sequence_native'])}
 proposals.append(native)
 if native['GRAVY']<=.5 and not native['Cys'] and not native['NXS_NXT']:selected.append(native)
 lines=next((out/'seqs').glob('*.fa')).read_text().splitlines();pool=[]
 for i,line in enumerate(lines):
  if not line.startswith('>T='):continue
  seq=lines[i+1].strip();assert len(seq)==80
  assert all(seq[j-1]==bone['sequence_native'][j-1] for j in sorted(set(bone['fixed_positions'])|set(bone['locked_polar_partner_positions'])))
  temp=float(re.search(r'T=([0-9.]+)',line).group(1));score=float(re.search(r'(?:^|, )score=([0-9.]+)',line).group(1))
  x={**common,'context':'complex','sequence':seq,'temperature':temp,'MPNN_score':score,'core_sequence_verified':True,**props(seq)}
  pool.append(x);proposals.append(x)
 for k,temp in enumerate([.1,.2],1):
  eligible=sorted([x for x in pool if x['temperature']==temp and x['GRAVY']<=.5 and not x['Cys'] and not x['NXS_NXT']],key=lambda x:x['MPNN_score'])
  for x in eligible:
   if all(sum(a!=b for a,b in zip(x['sequence'],y['sequence']))>=2 for y in selected if y['backbone_id']==bone['id']):
    selected.append({**x,'id':bone['id']+f'_c{k}'});break
 print(bone['id'],'sequences',sum(x['backbone_id']==bone['id'] for x in selected),flush=True)
(r/'sequence-proposals.json').write_text(json.dumps(proposals,indent=2))
(r/'fold-screen-selection.json').write_text(json.dumps(selected,indent=2))
(r/'fold-screen.fasta').write_text(''.join('>'+x['id']+'\n'+x['sequence']+'\n' for x in selected))
assert selected
