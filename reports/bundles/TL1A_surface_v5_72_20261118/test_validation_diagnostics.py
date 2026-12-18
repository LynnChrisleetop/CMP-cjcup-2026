import unittest
from pathlib import Path
import numpy as np
from validation_diagnostics import instrument
class Model:
 def predict(self,**kwargs):
  self.calls+=1;self.aux={'log':{'plddt':np.float32(.8),'i_ptm':np.float32(.1)},'pae':np.ones((3,3)),'plddt':np.ones(3)}
 def save_pdb(self,path):Path(path).write_text('MODEL\n')
 def __init__(self):self.calls=0
class Test(unittest.TestCase):
 def test_failed_artifact_and_restore(self):
  root=Path(__file__).parent/'test-output-validation'
  m=Model()
  def original(model,seq,name):
   model.predict(models=[0]);return {1:{'plddt':.8}},False
  result=instrument(original,root)(m,'AAA','failed')
  self.assertFalse(result[1]);self.assertEqual(m.calls,1)
  self.assertNotIn('predict',m.__dict__)
  self.assertTrue((root/'failed/model_0.pdb').exists())
  self.assertTrue((root/'failed/decision.json').exists())
 def test_exception_restores_predict(self):
  m=Model()
  def original(model,*args):raise RuntimeError('test')
  with self.assertRaises(RuntimeError):instrument(original,Path(__file__).parent/'test-output-validation')(m,'AAA','error')
  self.assertNotIn('predict',m.__dict__)
