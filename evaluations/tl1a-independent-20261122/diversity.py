from pathlib import Path
import json
import pyrosetta as pr
from pyrosetta.rosetta.protocols.hybridization import TMalign
from pyrosetta.rosetta.core.scoring.dssp import Dssp
from Bio.PDB import PDBParser,MMCIFParser,PDBIO
r=Path(__file__).resolve().parent
p=r.parents[1]
pr.init('-mute all')
out=r/'binder-structures';out.mkdir(exist_ok=True)
def extract(path,L,sid):
 m=(MMCIFParser(QUIET=True) if path.suffix=='.cif' else PDBParser(QUIET=True)).get_structure(sid,path)[0]
 chain=next(c for c in m if len(c)==L)
 file=out/(sid+'.pdb')
 io=PDBIO();io.set_structure(chain);io.save(str(file))
 return pr.pose_from_pdb(str(file))
ref={}
for sid,folder in [('alt80_design_3_0','competition-panel-20261122'),('alt80_R60K','competition-expansion-20261122')]:
 ref[sid]=extract(p/'evaluations'/folder/'TL1A/seed46'/sid/'model.pdb',80,sid)
rows=[]
for arm in ('anchored80','broad90'):
 for x in json.loads((r/arm/'selected.json').read_text()):
  L=len(x['sequence']);sid=x['id'];pose=extract(Path(x['source']),L,sid)
  ss=Dssp(pose).get_dssp_secstruct()
  comparisons={}
  for name,other in ref.items():
   tm=TMalign();assert tm.apply(pose,other)==0
   comparisons[name]=[float(tm.TMscore(80)),float(tm.TMscore(L))]
  rows.append(dict(id=sid,dssp=ss,TM_ref_and_candidate_normalized=comparisons))
(r/'backbone-diversity.json').write_text(json.dumps(rows,indent=2));print(rows)
