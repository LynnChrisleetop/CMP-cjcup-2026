
import unittest,copy,json
from pathlib import Path
import numpy as np
from test_stagegreedy import Fake,aux
from stagegreedy import install
from colabdesign.af.design import _af_design
class GradientFake(Fake):
 def __init__(self):
  super().__init__();self._params={'seq':np.array([[0.]])};self._state={'count':0};self.opt={'learning_rate':1.0}
 def step(self):
  x=int(self._params['seq'][0,0]);self.aux=aux([4,1,3][x],x)
  self._params['seq']+=1;self._state['count']+=1
  self._save_results(save_best=True);self._k+=1
 def design_logits(self,**kw):
  for _ in range(3):self.step()
class NativeStepHarness(GradientFake):
 step=_af_design.step
 def __init__(self):
  super().__init__();self.opt['norm_seq_grad']=False
  self._optimizer=lambda state,grad,params:({'count':state['count']+1},grad)
 def run(self,**kw):
  x=int(self._params['seq'][0,0]);self.aux=aux([4,1,3][x],x)
  self.aux['grad']={'seq':np.array([[-1.]])}
class RestoreTest(unittest.TestCase):
 def test_preupdate_alignment(self):
  out=Path(__file__).parent/'test-output-restore';out.mkdir(exist_ok=True)
  f=GradientFake();install(f,out,restore_stage_best=True);f.design_logits()
  self.assertEqual(float(f._params['seq'][0,0]),1)
  self.assertEqual(f._state['count'],1)
  self.assertEqual(f._k,3)
  self.assertEqual(float(f.aux['loss']),1)
  self.assertTrue(np.all(f.aux['seq']['logits'].argmax(-1)==1))
  rec=json.loads((out/'stage-restores.json').read_text())[0]
  self.assertEqual(rec['selected_step'],2)
  self.assertEqual(rec['completed_step_counter'],3)
 def test_installed_colabdesign_step_alignment(self):
  out=Path(__file__).parent/'test-output-native-step';out.mkdir(exist_ok=True)
  f=NativeStepHarness();install(f,out,restore_stage_best=True);f.design_logits()
  self.assertEqual(float(f._params['seq'][0,0]),1)
  self.assertEqual(f._state['count'],1)
  self.assertEqual(f._k,3)
  self.assertEqual(float(f.aux['loss']),1)
 def test_disabled_preserves_last_state(self):
  out=Path(__file__).parent/'test-output-no-restore';out.mkdir(exist_ok=True)
  f=GradientFake();install(f,out);f.design_logits()
  self.assertEqual(float(f._params['seq'][0,0]),3)
  self.assertEqual(f._state['count'],3)
if __name__=='__main__':unittest.main()
