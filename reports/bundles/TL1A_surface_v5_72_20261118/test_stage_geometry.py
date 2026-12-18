
import unittest
from unittest.mock import patch
from pathlib import Path
import numpy as np
from stagegreedy import ca_clash_counts,install
from test_stagegreedy import Fake,aux
class BetterButClashing(Fake):
 def predict(self,seq,**kw):
  x=int(seq[0,0]);self.aux=aux(2 if x==0 else 1,x);return self.aux
class GeometryTest(unittest.TestCase):
 def test_cross_chain_overlapping_numbers(self):
  pos=np.zeros((2,3,37,3));mask=np.zeros((2,3,37));mask[:,:,1]=1
  pos[0,:,1,:]=[[0,0,0],[1,0,0],[0,2,0]]
  pos[1,:,1,:]=[[0,0,0],[1,0,0],[0,10,0]]
  a={'all':{'atom_positions':pos,'atom_mask':mask,'residue_index':np.array([[1,2,1],[1,2,1]])}}
  self.assertEqual(ca_clash_counts(a,2),[2,0])
  pos[0,2,1,0]=np.nan
  self.assertEqual(ca_clash_counts(a,2)[0],1000000000)
 def test_lower_loss_clashing_seed_and_mutant_rejected(self):
  out=Path(__file__).parent/'test-output-geometry';out.mkdir(exist_ok=True)
  f=BetterButClashing();install(f,out,geometry_guard=True);f.design_logits()
  with patch('stagegreedy.ca_clash_counts',side_effect=lambda a,n:[int(np.asarray(a['seq']['logits']).argmax(-1)[0,0]),0]):
   f.design_semigreedy(iters=30,tries=4,models=[0,1])
  self.assertEqual(float(f._tmp['best']['aux']['loss']),2)
  self.assertTrue(np.all(f._params['seq']==0))
if __name__=='__main__':unittest.main()
