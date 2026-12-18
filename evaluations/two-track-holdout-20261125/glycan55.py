from pathlib import Path
import subprocess,sys
p=Path.cwd();w=p/'evaluations/two-track-holdout-20261125';il=p/'evaluations/il7ra-holdout-20261125'
for name in ('il7_long_design_7_1','il7_long_design_3_1'):
 src=il/'risk'/name/'graft54.py';d=src.parent
 s=src.read_text().replace('ESM54-N182','ESM55-N182').replace('for seed in [54]','for seed in [55]').replace('/seed54/','/seed55/')
 f=d/'graft55.py';f.write_text(s)
 with (d/'graft55.log').open('w') as o:subprocess.run([sys.executable,str(f)],stdout=o,stderr=subprocess.STDOUT,check=True)
q=p/'evaluations/tl1a-rfd4-comparison-20261125/fixed_2';d=w/'fixed2-N133';d.mkdir(exist_ok=True)
for name in ('4BYH','3SGK','5FJI','6ZR4'):
 a=d/(name+'.pdb')
 if not a.exists():a.symlink_to(q/a.name)
s=(q/'graft.py').read_text().replace('[46,54]','[55]')
i=s.index('    source=');j=s.index(chr(10),i)
f=p/'evaluations/tl1a-prospective-20261123/seed55/tl_prospective_fixed_2/model.pdb'
s=s[:i]+'    source=Path('+repr(str(f))+')'+s[j:]
f=d/'graft55.py';f.write_text(s)
with (d/'graft55.log').open('w') as o:subprocess.run([sys.executable,str(f)],stdout=o,stderr=subprocess.STDOUT,check=True)
