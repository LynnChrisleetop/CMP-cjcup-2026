import json,sys
from pathlib import Path
import numpy as np
import jax
import jax.numpy as jnp
import pyrosetta
x=np.random.default_rng(17).normal(size=(64,64)).astype(np.float32)
y=np.random.default_rng(18).normal(size=(64,64)).astype(np.float32)
ref=x@y
res={}
for name,precision in [('default',jax.lax.Precision.DEFAULT),('highest',jax.lax.Precision.HIGHEST)]:
 z=np.asarray(jnp.matmul(jnp.asarray(x),jnp.asarray(y),precision=precision).block_until_ready())
 res[name]={'max_abs_error':float(np.max(np.abs(z-ref))),'finite':bool(np.isfinite(z).all()),'allclose':bool(np.allclose(z,ref,atol=1e-4,rtol=1e-4))}
pyrosetta.init('-mute all -ignore_unrecognized_res -ignore_zero_occupancy -corrections::beta_nov16 true -relax:default_repeats 1')
res['pyrosetta_initialized']=True
res['devices']=[str(d) for d in jax.devices()]
Path(sys.argv[1]).write_text(json.dumps(res,indent=2))
assert res['highest']['allclose'] and res['default']['finite']
print(json.dumps(res,indent=2))
