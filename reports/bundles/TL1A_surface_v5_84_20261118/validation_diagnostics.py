import json,functools
from pathlib import Path
import numpy as np

def instrument(original,root):
    root=Path(root)
    @functools.wraps(original)
    def wrapped(prediction_model,binder_sequence,mpnn_design_name,*args,**kwargs):
        dest=root/mpnn_design_name;dest.mkdir(parents=True,exist_ok=True)
        predict=prediction_model.predict
        had_instance='predict' in prediction_model.__dict__
        previous_instance=prediction_model.__dict__.get('predict')
        records=[]
        def traced(*a,**k):
            result=predict(*a,**k)
            model_ids=k.get('models',[])
            label='model_'+('_'.join(map(str,model_ids)) or str(len(records)))
            aux=prediction_model.aux
            rec={'models':model_ids,'metrics':{x:np.asarray(y).tolist() for x,y in aux['log'].items()}}
            records.append(rec)
            prediction_model.save_pdb(str(dest/(label+'.pdb')))
            arrays={x:np.asarray(aux[x]) for x in ['pae','plddt'] if x in aux}
            np.savez_compressed(dest/(label+'.npz'),**arrays)
            (dest/'metrics.json').write_text(json.dumps(records,indent=2))
            print('VALIDATION_DIAGNOSTIC '+json.dumps({'design':mpnn_design_name,**rec}),flush=True)
            return result
        prediction_model.predict=traced
        try:
            output=original(prediction_model,binder_sequence,mpnn_design_name,*args,**kwargs)
            (dest/'decision.json').write_text(json.dumps({'sequence':binder_sequence,'pass_af2_filters':bool(output[1]),'prediction_stats':output[0]},indent=2))
            return output
        finally:
            if had_instance:prediction_model.predict=previous_instance
            else:del prediction_model.predict
    return wrapped
