from pathlib import Path
import json
import runpy
import sys
import jax.numpy as jnp
import numpy as np
import colabdesign
from functions import colabdesign_utils as bcd
from colabdesign.af.loss import _get_con_loss, get_dgram_bins

here=Path(__file__).resolve().parent
plan=json.loads(Path(sys.argv[1]).read_text())
config=plan['grouped_contact_term']
original=bcd.mk_afdesign_model

def grouped_model(*args, **kwargs):
    af=original(*args,**kwargs)
    old_prep=af.prep_inputs
    def prepare(*args,**kwargs):
        old_prep(*args,**kwargs)
        positions=np.asarray(af._pdb['idx']['residue'])[:af._target_len]
        subsets=[[int(np.flatnonzero(positions==i)[0]) for i in group] for group in config['anchor_groups_construct']]
        flat=[i for g in subsets for i in g]
        assert len(flat)==len(set(flat)) and len(flat)>=3
        target_length=af._target_len
        def loss(inputs,outputs):
            bins=get_dgram_bins(outputs)
            distogram=outputs['distogram']['logits']
            losses=_get_con_loss(distogram[:target_length,target_length:],bins,
                                 cutoff=config['distance_A'],binary=True)
            best_by_anchor=jnp.min(losses[jnp.array(flat)],axis=-1)
            best_per_group=jnp.stack([jnp.min(losses[jnp.array(g)]) for g in subsets])
            weakest_group=jnp.max(best_per_group)
            required_anchor=jnp.sort(best_by_anchor)[config['min_anchors']-1]
            return {'grouped_anchor':0.5*(weakest_group+required_anchor)}
        af._callbacks['model']['loss'].append(loss)
        af.opt['weights']['grouped_anchor']=config['weight']
    af.prep_inputs=prepare
    return af
bcd.mk_afdesign_model=grouped_model
colabdesign.mk_afdesign_model=grouped_model
runpy.run_path(str(here/'bindcraft-run.py'),run_name='__main__')
