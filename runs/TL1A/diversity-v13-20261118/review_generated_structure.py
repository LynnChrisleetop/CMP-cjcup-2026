from pathlib import Path
import json,itertools
import pyrosetta
from pyrosetta.rosetta.protocols.hybridization import TMalign
from pyrosetta.rosetta.core.scoring.dssp import Dssp
r=Path(__file__).resolve().parent
pyrosetta.init('-mute all -ignore_unrecognized_res true -ignore_zero_occupancy false')
locked=json.loads((r/'locked-shortlist.json').read_text());refs={}
folder=r/'control-geometry';folder.mkdir(exist_ok=True)
for sid,f in locked['representatives'].items():
 text=''.join(line+'\n' for line in Path(f).read_text().splitlines() if line.startswith('ATOM') and line[21]=='D')+'END\n'
 dest=folder/(sid+'.binder.pdb');dest.write_text(text)
 refs[sid]=pyrosetta.pose_from_pdb(str(dest))
test=TMalign();assert test.apply(refs[locked['priority']],refs[locked['priority']])==0
selfscore=float(test.TMscore(80));assert selfscore>.999
def metrics(pose):
 ss=Dssp(pose).get_dssp_secstruct()
 groups=[];i=0
 for key,g in itertools.groupby(ss):
  n=len(list(g))
  if key=='H' and n>=8:groups.append([i+1,i+n])
  i+=n
 return ss,groups
out=[]
for item in json.loads((r/'generated-review.json').read_text()):
 pose=pyrosetta.pose_from_pdb(item['binder_pdb'])
 assert pose.total_residue()==item['binder_length']
 ss,helices=metrics(pose);scores={}
 for sid,ref in refs.items():
  t=TMalign();code=t.apply(pose,ref);assert code==0,code
  scores[sid]={'TM_normalized_new_length':float(t.TMscore(pose.total_residue())),'TM_normalized_control_length':float(t.TMscore(ref.total_residue()))}
 out.append({'id':item['id'],'stage':item['stage'],'DSSP':ss,'helices_min8':helices,'helical_fraction':ss.count('H')/len(ss),'TM_vs_locked':scores,'independent_fold_screen':all(max(x.values())<.5 for x in scores.values()),'scope':'Generated backbone comparison only; independent predictions still required.'})
(r/'generated-structure-review.json').write_text(json.dumps({'self_TM_test':selfscore,'records':out},indent=2))
for x in out:print(x['id'],x['stage'],x['helices_min8'],x['TM_vs_locked'])
