from pathlib import Path
import numpy as np,jax.numpy as jnp,json
from colabdesign.af.inputs import update_seq
r=Path(__file__).resolve().parent
d=np.load(r/'multimer_physical4_msa128/MSA-features.npz')
q=d['msa'][0];assert q.max()<20
inp={'msa_feat':jnp.zeros((1,572,49))}
update_seq(jnp.eye(20)[q][None,:,:],inp)
err=float(np.abs(np.asarray(inp['msa_feat'])[0]-d['msa_feat'][0]).max())
assert err==0,err
(r/'MSA-feature-tests.json').write_text(json.dumps({'query_row_exactly_matches_native_ColabDesign_encoding':True,'max_error':err,'binder_homolog_rows_masked':bool((d['msa_mask'][1:,492:]==0).all()),'scope':'Custom 128-row feature injection; not the official complete AF2/ColabFold MSA preprocessing workflow. Treat as diagnostic only.'},indent=2))
print('MSA query encoding check PASS')
