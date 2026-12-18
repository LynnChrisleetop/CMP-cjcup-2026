import sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root))
import common as c
c.plan['screen_seed']=69
work=here/'fixed-backbone'
prior=root.parent/'two-track-protocol-scaffold-20261125/TL1A/rfd3/inference/seed69'
dest=work/'inference/seed69'
dest.mkdir(parents=True,exist_ok=True)
for cid in ('tl_prospective_fixed_2','tl_dualmotif69_2_1'):
 f=dest/cid
 if not f.exists():f.symlink_to(prior/cid,target_is_directory=True)
sys.argv=[str(root/'evaluate.py'),str(work),'TL1A','independent',*sys.argv[1:]]
source=(root/'evaluate.py').read_text()
needle="if mode=='independent' and any(x.get('backbone',x['id'])==family for x in kept):"
if needle in source:source=source.replace(needle,"if False:",1)
exec(compile(source,str(root/'evaluate.py'),'exec'),{'__name__':'__main__','__file__':str(root/'evaluate.py')})
