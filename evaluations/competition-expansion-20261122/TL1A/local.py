from pathlib import Path
import sys,json
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[2];t=p/'runs/TL1A'
sys.path.insert(0,str(t/'polar-direction-beta-v20-20261120'))
from polar_utils import pyrosetta as pr,R,sf,pack,coords
prev=p/'evaluations/competition-panel-20261122/TL1A'
seed=int(sys.argv[1])
parser=PDBParser(QUIET=True)
g=parser.get_structure('gly',prev/f'alt80-N133/expanded-seed{seed}-N133-glycans.pdb')[0]
radius=dict(C=1.7,N=1.55,O=1.52,S=1.8)
sugar=[a for c in 'GHI' for a in g[c].get_atoms() if a.element in radius]
rad_g=np.array([radius[a.element] for a in sugar])
posefile=prev/f'seed{seed}/alt80_design_3_0/model.pdb'
rows=[]
for sid,edits in [('parent',{}),('alt80_L78Q',{78:'GLN'}),('alt80_R60K',{60:'LYS'}),('alt80_L78N',{78:'ASN'})]:
 p=pr.pose_from_pdb(str(posefile))
 assert p.total_residue()==620 and p.pdb_info().chain(541)=='D'
 bb=coords(p,list(range(1,621)))
 for index,aa in edits.items():R.protocols.simple_moves.MutateResidue(540+index,aa).apply(p)
 pack(p,False,[599,600,601,617,618,619],[])
 assert np.max(np.abs(coords(p,list(range(1,621)))-bb))<.002
 iam=R.protocols.analysis.InterfaceAnalyzerMover()
 iam.set_interface(R.core.pose.DockingPartners.docking_partners_from_string('ABC_D'))
 iam.set_scorefunction(sf);iam.set_pack_input(False);iam.set_pack_separated(True)
 iam.apply(p)
 f=r/f'local-{seed}-{sid}.pdb';p.dump_pdb(str(f))
 q=parser.get_structure('p',f)[0]
 ba=[a for a in q['D'].get_atoms() if a.element in radius]
 dd=cdist([a.coord for a in sugar],[a.coord for a in ba])
 ov=rad_g[:,None]+np.array([radius[a.element] for a in ba])[None,:]-dd
 rows.append(dict(seed=seed,id=sid,interface_dG_REU=float(iam.get_interface_dG()),fixed_glycan_min_A=float(dd.min()),fixed_glycan_severe_pairs=int((ov>.6).sum())))
(r/f'local-{seed}.json').write_text(json.dumps(rows,indent=2))
print(rows)
