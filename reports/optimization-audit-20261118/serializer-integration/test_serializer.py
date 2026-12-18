
import sys,types,json
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
p=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(p/'reports/bundles/TL1A_stagegreedy_v2_20261118'))
from stagegreedy import install
from test_stagegreedy import Fake
from colabdesign.af.utils import _af_utils
f=Fake();f._lengths=[1,2]
f.save_pdb=types.MethodType(_af_utils.save_pdb,f)
mask=np.zeros((2,3,37));mask[:,:,:4]=1
f.aux["all"]={"aatype":np.zeros((2,3),dtype=int),"residue_index":np.array([[0,50,51],[0,50,51]]),
 "atom_positions":np.zeros((2,3,37,3)),"atom_mask":mask,"plddt":np.ones((2,3))*.8}
out=Path(__file__).parent
install(f,out)
f.save_pdb(str(out/'primary.pdb'))
f.save_pdb(str(out/'ensemble.pdb'),aux=f.aux)
parser=PDBParser(QUIET=True)
counts={name:len(list(parser.get_structure(name,out/(name+'.pdb')).get_models())) for name in ['primary','ensemble']}
assert counts=={'primary':1,'ensemble':2},counts
assert f.aux['all']['plddt'].shape==(2,3)
(out/'result.json').write_text(json.dumps({'status':'PASS','model_counts':counts,'installed_serializer':'colabdesign.af.utils._af_utils.save_pdb','parser':'Bio.PDB.PDBParser'},indent=2))
print(counts)
