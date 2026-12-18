import torch,json,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
a,b=[torch.load(r/'masks'/f'{s}.pt',weights_only=True) for s in (44,47)]
hybrid=torch.cat([a['masked'][...,:219],b['masked'][...,219:]],dim=-1)
def removed(m):return int((a['mask']&~m).sum())
delta=(a['masked']^hybrid)
out=dict(full_removed=removed(a['masked']),prior_removed=removed(hybrid),target_equal=torch.equal(hybrid[...,:219],a['masked'][...,:219]),different_binder_cells=int(delta[...,219:].sum()),different_tokens_1based=(torch.where(delta.any(dim=(0,1)))[0]+1).tolist(),full_sha256=hashlib.sha256(a['masked'].numpy().tobytes()).hexdigest())
assert out['prior_removed']==16554 and out['full_removed']==15486
(r/'historical-mask-audit.json').write_text(json.dumps(out,indent=2));print(out)
