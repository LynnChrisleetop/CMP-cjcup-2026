
"""Isolated experimental instrumentation. No changes to installed ColabDesign."""
import json, types, math
from pathlib import Path
import numpy as np
import jax
from colabdesign.shared.utils import copy_dict
AA="ARNDCQEGHILKMFPSTWYV"

def choose(parent, mutants):
    # Stable ties retain parent. Invalid mutants never displace a finite parent.
    def loss(x):
        v=float(x["aux"]["loss"])
        return v if math.isfinite(v) else float("inf")
    if not math.isfinite(loss(parent)):
        raise ValueError("Non-finite parent prediction")
    return min([parent]+mutants,key=loss)

def ca_clash_counts(aux,target_len):
    all_aux=aux["all"]
    positions=np.asarray(all_aux["atom_positions"])[:,:,1,:]
    masks=np.asarray(all_aux["atom_mask"])[:,:,1]>0
    indices=np.asarray(all_aux["residue_index"])
    counts=[]
    for xyz,mask,idx in zip(positions,masks,indices):
        if not np.isfinite(xyz[mask]).all():
            counts.append(1000000000);continue
        xyz=np.round(xyz.astype(float),3)
        n=len(xyz);side=np.arange(n)<target_len
        same_side=side[:,None]==side[None,:]
        neighbors=same_side & (np.abs(idx[:,None]-idx[None,:])<=1)
        distances=np.sum((xyz[:,None,:]-xyz[None,:,:])**2,axis=-1)
        valid=mask[:,None]&mask[None,:]&~neighbors
        counts.append(int(np.count_nonzero(np.triu(valid & (distances<2.5**2),1))))
    return counts

def clone_state(tree):
    return jax.tree_util.tree_map(lambda x:x.copy() if hasattr(x,"copy") else x,tree)

def install(model, directory, restore_stage_best=False, geometry_guard=False):
    root=Path(directory);root.mkdir(parents=True,exist_ok=True)
    state={"stage":"initial","confidence":None,"catalog":[]}
    state.update(capture_optimizer=False,pre_step=None,best_state=None,restores=[])
    if restore_stage_best:
        original_step=model.step
        def step(*args,**kwargs):
            if state["capture_optimizer"]:
                state["pre_step"]={"params":clone_state(model._params),"optimizer":clone_state(model._state),
                                   "opt":clone_state(model.opt),"step":int(model._k)+1}
            try:
                return original_step(*args,**kwargs)
            finally:
                state["pre_step"]=None
        model.step=step
    original_pdb=model.save_pdb
    def save_pdb(filename=None,get_best=True,renum_pdb=True,aux=None):
        # Downstream clash scorer is single-model only. Explicit snapshot exports retain ensemble.
        if aux is None:
            source=model._tmp.get("best",{}).get("aux",model.aux) if get_best else model.aux
            aux=dict(source)
            aux["all"]=jax.tree_util.tree_map(lambda x:x[:1],source["all"])
        return original_pdb(filename=filename,get_best=False,renum_pdb=renum_pdb,aux=aux)
    model.save_pdb=save_pdb
    original_save=model._save_results
    def save(self,*args,**kwargs):
        result=original_save(*args,**kwargs)
        aux=kwargs.get("aux") or (args[0] if args else self.aux)
        if state["capture_optimizer"] and state["pre_step"] is not None:
            loss=float(aux["loss"])
            if math.isfinite(loss) and (state["best_state"] is None or loss<state["best_state"]["loss"]):
                state["best_state"]={**state["pre_step"],"loss":loss}
        score=float(np.asarray(aux["plddt"])[-self._binder_len:].mean())
        if math.isfinite(score) and (state["confidence"] is None or score>state["confidence"][0]):
            state["confidence"]=(score,copy_dict(aux))
        return result
    model._save_results=types.MethodType(save,model)
    def export(aux,label,kind):
        logits=np.asarray(aux["seq"]["logits"])
        seq=logits.argmax(-1).reshape(-1)[-model._binder_len:]
        sequence="".join(AA[int(i)] for i in seq)
        stem=root/label
        model.save_pdb(str(stem)+".pdb",aux=aux)
        if "all" in aux:
            n=len(aux["all"]["plddt"])
            for i in range(n):
                individual=dict(aux)
                individual["all"]=jax.tree_util.tree_map(lambda x:x[i:i+1],aux["all"])
                model.save_pdb(str(stem)+f".model_{i+1}.pdb",aux=individual)
        arrays={"logits":logits}
        if "pae" in aux:arrays["pae_angstrom"]=np.asarray(aux["pae"])
        arrays["plddt_0_to_1"]=np.asarray(aux["plddt"])
        if "all" in aux:
            if "pae" in aux["all"]:arrays["pae_models_angstrom"]=np.asarray(aux["all"]["pae"])
            if "plddt" in aux["all"]:arrays["plddt_models_0_to_1"]=np.asarray(aux["all"]["plddt"])
        np.savez_compressed(str(stem)+".npz",**arrays)
        Path(str(stem)+".fasta").write_text(">"+label+" provisional_discrete_sequence\n"+sequence+"\n")
        record={"label":label,"representation":kind,"sequence":sequence,
                "binder_plddt":float(np.asarray(aux["plddt"])[-model._binder_len:].mean()),
                "loss":float(aux["loss"]),"log":{k:np.asarray(v).tolist() for k,v in aux["log"].items()},
                "note":"Auxiliary structure snapshot, not optimizer restart checkpoint or accepted binder."}
        Path(str(stem)+".json").write_text(json.dumps(record,indent=2))
        state["catalog"].append(record)
        (root/"index.json").write_text(json.dumps(state["catalog"],indent=2))
    counts={}
    for name in ["design_logits","design_soft","design_hard"]:
        original=getattr(model,name)
        def wrap(*args,_name=name,_original=original,**kwargs):
            counts[_name]=counts.get(_name,0)+1
            label=_name+"_"+str(counts[_name]);state["stage"]=label;state["confidence"]=None
            state["best_state"]=None
            state["capture_optimizer"]=restore_stage_best
            try:
                result=_original(*args,**kwargs)
            finally:
                state["capture_optimizer"]=False
            if "aux" in model._tmp["best"]:export(model._tmp["best"]["aux"],label+"_best_loss","design_representation")
            if state["confidence"] is not None:export(state["confidence"][1],label+"_best_confidence","design_representation")
            state["confidence"]=None
            if restore_stage_best:
                saved=state["best_state"]
                if saved is None:raise RuntimeError("No pre-step optimizer state captured for "+label)
                model._params=saved["params"];model._state=saved["optimizer"];model.opt=saved["opt"]
                model.aux=copy_dict(model._tmp["best"]["aux"])
                record={"stage":label,"selected_step":saved["step"],"loss":saved["loss"],
                        "state_alignment":"parameters and optimizer captured BEFORE the forward/gradient step",
                        "rng":"not rewound; future stochastic samples remain fresh",
                        "completed_step_counter":int(model._k)}
                state["restores"].append(record)
                (root/"stage-restores.json").write_text(json.dumps(state["restores"],indent=2))
                np.savez_compressed(str(root/(label+"_restored_parameters"))+".npz",seq=np.asarray(model._params["seq"]))
                print("STAGE_RESTORE "+json.dumps(record),flush=True)
                state["best_state"]=None
            return result
        setattr(model,name,wrap)
    def greedy(self,iters=30,tries=4,dropout=False,save_best=True,seq_logits=None,e_tries=None,**kwargs):
        # Fixed ensemble makes all parent, mutant and rescued-stage scores comparable.
        models=kwargs.pop("models",None)
        kwargs.pop("num_models",None);kwargs.pop("sample_models",None)
        verbose=kwargs.pop("verbose",1)
        model_nums=self._get_model_nums(num_models=2,sample_models=False,models=models)
        predict_args=dict(model_nums=model_nums,dropout=False,hard=True,soft=False,verbose=False,return_aux=True,**kwargs)
        candidates={}
        for item in state["catalog"]:
            candidates.setdefault(item["sequence"],item["label"])
        best_aux=self._tmp.get("best",{}).get("aux",self.aux)
        onehot=np.asarray(best_aux["seq"]["logits"]).argmax(-1)
        sequence="".join(AA[int(i)] for i in onehot.reshape(-1)[-self._binder_len:])
        candidates.setdefault(sequence,"onehot_entry")
        rescored=[]
        for sequence,origin in candidates.items():
            seq=np.array([[AA.index(a) for a in sequence]])
            aux=self.predict(seq=seq,**predict_args)
            item={"aux":copy_dict(aux),"seq":seq,"origin":origin}
            if geometry_guard:item["ca_clashes"]=ca_clash_counts(aux,self._target_len)
            if math.isfinite(float(aux["loss"])):rescored.append(item)
            export(aux,"discrete_"+origin,"discrete_fixed_two_model_prediction")
        if not rescored:raise RuntimeError("No finite discrete starting candidate")
        clean=[x for x in rescored if not geometry_guard or x["ca_clashes"][0]==0]
        parent=min(clean or rescored,key=lambda x:float(x["aux"]["loss"]))
        self.clear_best() # no comparisons between previous single-model and new ensemble losses
        state["confidence"]=None
        self.aux=parent["aux"];self.set_seq(seq=parent["seq"],bias=self._inputs["bias"])
        self._save_results(save_best=True,verbose=verbose)
        if geometry_guard and not clean:
            export(parent["aux"],"geometry_rejected_start","discrete_fixed_two_model_prediction")
            (root/"geometry-rejection.json").write_text(json.dumps({"reason":"No primary-model clash-free discrete starting sequence","clashes":[x["ca_clashes"] for x in rescored]},indent=2))
            print("GEOMETRY_REJECT: no clash-free starting sequence; native final clash filter will reject.",flush=True)
            return
        if seq_logits is None:seq_logits=0
        events=[]
        for i in range(iters):
            seq=parent["seq"]
            plddt=np.asarray(parent["aux"]["plddt"])[self._target_len:]
            mutants=[]
            for t in range(int(tries)):
                mut=self._mutate(seq=seq.copy(),plddt=plddt,logits=seq_logits+self._inputs["bias"])
                aux=self.predict(seq=mut,**predict_args)
                item={"seq":np.array(mut),"aux":copy_dict(aux)}
                if geometry_guard:item["ca_clashes"]=ca_clash_counts(aux,self._target_len)
                mutants.append(item)
            feasible=[x for x in mutants if not geometry_guard or x["ca_clashes"][0]==0]
            winner=choose(parent,feasible)
            events.append({"iteration":i+1,"parent_loss":float(parent["aux"]["loss"]),
                           "mutant_losses":[float(x["aux"]["loss"]) for x in mutants],
                           "accepted":winner is not parent,"selected_loss":float(winner["aux"]["loss"]),
                           "models":np.asarray(model_nums).tolist(),"mutant_ca_clashes":[x.get("ca_clashes") for x in mutants],"parent_ca_clashes":parent.get("ca_clashes")})
            parent=winner
            self.aux=parent["aux"];self.set_seq(seq=parent["seq"],bias=self._inputs["bias"])
            self._save_results(save_best=save_best,verbose=verbose);self._k+=1
            (root/"greedy-events.json").write_text(json.dumps(events,indent=2))
            export(parent["aux"],"greedy_current","discrete_fixed_two_model_prediction")
            # No early time-based stop; stop only after 10 consecutive nonimproving rounds.
            if len(events)>=10 and not any(x["accepted"] for x in events[-10:]):break
        self.aux=copy_dict(self._tmp["best"]["aux"])
        export(self.aux,"greedy_final","discrete_fixed_two_model_prediction")
        state["confidence"]=None
    model.design_semigreedy=types.MethodType(greedy,model)
