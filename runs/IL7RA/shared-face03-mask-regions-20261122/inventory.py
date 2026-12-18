import torch,json
from pathlib import Path
r=Path(__file__).resolve().parent
a,b=[torch.load(r/'masks'/f'{s}.pt',weights_only=True) for s in (44,47)]
assert torch.equal(a['mask'],b['mask'])
x,y=[(z['mask']&~z['masked']).any(dim=(0,1))[:219] for z in (a,b)]
def cols(z):return (torch.where(z)[0]+21).tolist()
d=dict(only44=cols(x&~y),only47=cols(y&~x),both=cols(x&y))
(r/'column-differences.json').write_text(json.dumps(d,indent=2));print(d)
