from pathlib import Path
import json,re,subprocess,os
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[2]
b=p.parents[2]
m=PDBParser(QUIET=True).get_structure('proposal',r/'parent_pose.pdb')[0]
t=[a for c in 'ABC' for a in m[c].get_atoms() if a.element not in ('H','D')]
d=list(m['D']);seq=''.join(seq1(z.resname) for z in d)
ns=[m[c].child_list[61]['ND2'].coord for c in 'ABC']
xyz=lambda atoms:[a.coord for a in atoms]
settings=[]
for j,z in enumerate(d,1):
 aa=[a for a in z if a.element not in ('H','D')]
 dt=float(cdist(xyz(aa),xyz(t)).min())
 dg=float(cdist(xyz(aa),ns).min())
 if 2.8<=dt<=5.0 and dg>=8 and seq[j-1] not in 'CGP' and j not in (60,78):
  settings.append((dt,j))
editable=sorted(j for _,j in sorted(settings)[:6])
assert editable
fixed=[j for j in range(1,81) if j not in editable]
(r/'fixed.jsonl').write_text(json.dumps({'parent_pose':{'A':list(range(1,181)),'B':list(range(1,181)),'C':list(range(1,181)),'D':fixed}})+'\n')
out=r/'mpnn';out.mkdir(exist_ok=True)
cmd=[str(b/'opt/boltzgen-v6-env/bin/python'),str(b/'opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py'),'--pdb_path',str(r/'parent_pose.pdb'),'--pdb_path_chains','D','--fixed_positions_jsonl',str(r/'fixed.jsonl'),'--use_soluble_model','--omit_AAs','C','--num_seq_per_target','16','--sampling_temp','0.1 0.2','--seed','61122','--out_folder',str(out)]
with (out/'run.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4'))
lines=(out/'seqs/parent_pose.fa').read_text().splitlines()
rows={}
for j,x in enumerate(lines):
 if not x.startswith('>T='):continue
 s=lines[j+1].strip()
 assert len(s)==80 and all(s[k-1]==seq[k-1] for k in fixed)
 edits=[k for k in editable if s[k-1]!=seq[k-1]]
 if not 1<=len(edits)<=4 or re.search('N[^P][ST]',s):continue
 sc=float(re.search(r', score=([0-9.]+)',x).group(1))
 analyzer=ProteinAnalysis(s)
 rows[s]=dict(sequence=s,edits=edits,mpnn=sc,instability=analyzer.instability_index(),GRAVY=analyzer.gravy())
history=set()
for f in (p/'registry/candidates.tsv',):
 import csv
 with f.open() as h:history.update(z['sequence'] for z in csv.DictReader(h,delimiter='\t') if z['target_id']=='TL1A')
ranked=sorted((x for s,x in rows.items() if s not in history),key=lambda x:(x['instability']>65,x['mpnn'],len(x['edits'])))
assert ranked
for j,x in enumerate(ranked,1):x['id']=f'alt80_mpnn61122_{j:02}'
(r/'proposals.json').write_text(json.dumps(dict(editable=editable,proposals=ranked),indent=2))
(r/'inputs/sequences.json').write_text(json.dumps({ranked[0]['id']:ranked[0]['sequence']}))
print('editable',editable,'new proposals',len(ranked),'selected',ranked[0]['id'],flush=True)
