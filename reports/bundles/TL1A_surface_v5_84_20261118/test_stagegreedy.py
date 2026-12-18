
import json, unittest, tempfile, copy
from pathlib import Path
import numpy as np
from stagegreedy import choose,install
def aux(loss,seq=0,confidence=.75):
 return {"loss":np.array(loss),"log":{"loss":loss,"models":[0,1]},
         "plddt":np.array([.9,confidence,confidence]),"seq":{"logits":np.eye(20)[np.array([[seq,seq]])]}}
class Fake:
 _binder_len=2
 _target_len=1
 def __init__(self):
  self._tmp={"best":{}};self._inputs={"bias":np.zeros((1,2,20))}
  self._k=0;self.aux=aux(2);self.calls=[];self._params={"seq":np.zeros((1,2,20))}
 def _save_results(self,**kw):
  if "aux" not in self._tmp["best"] or float(self.aux["loss"])<float(self._tmp["best"]["aux"]["loss"]):
   self._tmp["best"]={"aux":copy.deepcopy(self.aux)}
 def design_logits(self,**kw):
  self.aux=aux(2,0,.75);self._save_results(save_best=True)
  self.aux=aux(3,1,.8);self._save_results(save_best=True)
 def design_soft(self,**kw):self.design_logits(**kw)
 def design_hard(self,**kw):self.design_logits(**kw)
 def save_pdb(self,filename=None,aux=None,**kw):
  if filename is not None:Path(filename).write_text("TEST "+str(float(aux["loss"])))
  return aux
 def _get_model_nums(self,**kw):return [0,1]
 def predict(self,seq,**kw):
  assert kw["dropout"] is False and kw["hard"] is True and kw["soft"] is False
  assert kw["model_nums"]==[0,1]
  self.calls.append(np.array(seq))
  self.aux=aux(2 if int(seq[0,0])==0 else 3,int(seq[0,0]))
  return self.aux
 def set_seq(self,seq,bias):self._params["seq"]=np.array(seq)
 def clear_best(self):self._tmp["best"]={}
 def _mutate(self,seq,**kw):seq[:]=1;return seq
class Test(unittest.TestCase):
 def test_choice(self):
  p={"aux":aux(2)}
  for loss in [3,2,np.nan,np.inf]:
   self.assertIs(choose(p,[{"aux":aux(loss)}]),p)
  m={"aux":aux(1)};self.assertIs(choose(p,[m]),m)
  with self.assertRaises(ValueError):choose({"aux":aux(np.nan)},[])
 def test_single_model_downstream(self):
  out=Path(__file__).parent/"test-output-model";out.mkdir(exist_ok=True)
  f=Fake();f.aux["all"]={"plddt":np.ones((2,3)),"atom_positions":np.zeros((2,3,37,3))}
  original=f.aux["all"]
  install(f,out)
  saved=f.save_pdb()
  self.assertEqual(saved["all"]["plddt"].shape,(1,3))
  self.assertEqual(original["plddt"].shape,(2,3))
  self.assertIs(f.aux["all"],original)
  explicit=f.save_pdb(aux=f.aux)
  self.assertEqual(explicit["all"]["plddt"].shape,(2,3))
 def test_capture_and_greedy(self):
  # Explicit test directory remains under the competition project.
  out=Path(__file__).parent/"test-output";out.mkdir(exist_ok=True)
  f=Fake();install(f,out)
  np.random.seed(42);rng=np.random.get_state()
  f.design_logits()
  self.assertTrue(np.array_equal(rng[1],np.random.get_state()[1]))
  self.assertEqual(float(f.aux["loss"]),3)
  index=json.loads((out/"index.json").read_text())
  self.assertEqual([x["loss"] for x in index],[2,3])
  self.assertEqual((out/"design_logits_1_best_loss.fasta").read_text().splitlines()[1],"AA")
  f.design_semigreedy(iters=30,tries=4,models=[0,1])
  events=json.loads((out/"greedy-events.json").read_text())
  self.assertEqual(len(events),10)
  self.assertTrue(all(not e["accepted"] for e in events))
  self.assertEqual(float(f._tmp["best"]["aux"]["loss"]),2)
  self.assertTrue(np.all(f._params["seq"]==0))
if __name__=="__main__":unittest.main()
