from pathlib import Path
import json,time,subprocess,os
from Bio.PDB import PDBParser,PDBIO,Structure,Model,Chain
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A'
seqs=json.loads((r/'sequences.json').read_text())
template=(runs/'interface-recovery-v11-20261118/representatives/d20_v11_07/refine_sidechains.py').read_text().replace('==572','==620').replace('range(1,573)','range(1,621)')
for sid in ['d20_v12_02','d20_v12_07']:
 source=runs/'af2-interface-consensus-v12-20261118'/sid
 deadline=time.monotonic()+3600
 while time.monotonic()<deadline:
  f=source/'results.json'
  if f.exists() and any(x['model']=='model_1' for x in json.loads(f.read_text())):break
  time.sleep(10)
 else:raise TimeoutError(sid)
 dest=r/'representatives'/sid;dest.mkdir(parents=True,exist_ok=True)
 model=PDBParser(QUIET=True).get_structure('s',source/'model_1.pdb')[0]
 st=Structure.Structure('s');m=Model.Model(0);st.add(m)
 for old,chid in zip(model,'ABCD'):
  ch=Chain.Chain(chid);m.add(ch)
  for i,res in enumerate(old,1):
   x=res.copy();x.id=(' ',i,' ');ch.add(x)
 io=PDBIO();io.set_structure(st);io.save(str(dest/'source_AF2.pdb'))
 (dest/'sequence.txt').write_text(seqs[sid]+'\n');(dest/'refine_sidechains.py').write_text(template)
 (dest/'provenance.json').write_text(json.dumps({'source':str(source/'model_1.pdb'),'selection':'model_1 fixed before final ranking; original native confidence/PAE kept for ranking','canonicalization':'chains ABCD; each chain renumbered from1, no coordinate changes beyond PDB formatting','purpose':'optional physical sidechain cleanup, no design or backbone motion'},indent=2))
 with (dest/'refine.log').open('w') as f:subprocess.run(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(dest/'refine_sidechains.py')],stdout=f,stderr=subprocess.STDOUT,check=True)
 print(sid,'representative complete',flush=True)
