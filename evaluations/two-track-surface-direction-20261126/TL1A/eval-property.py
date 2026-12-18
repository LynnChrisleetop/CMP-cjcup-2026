import sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root))
work=here/'property-pair'
sys.argv=[str(root/'evaluate.py'),str(work),'TL1A','property',*sys.argv[1:]]
source=(root/'evaluate.py').read_text()
needle="active={x['id']:{'independent'} if mode=='independent' else {'score','property'} for x in picked}"
assert needle in source
source=source.replace(needle,"active={x['id']:{'property'} for x in picked}",1)
exec(compile(source,str(root/'evaluate.py'),'exec'),{'__name__':'__main__','__file__':str(root/'evaluate.py')})
