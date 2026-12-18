from pathlib import Path
import json,subprocess,sys,hashlib
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
import numpy as np
E=Path.cwd();w=E/'il7ra-independent-pilot-20261125';core=E/'two-track-symmetry-review-20261125/review-waves.py'
ns={}
exec(core.read_text().split('pdirs=')[0],ns)
read,metrics=ns['read'],ns['metrics'];ps=PDBParser(QUIET=True)
cid='il7_boltz_independent_design_3_0';pid='il7_long_design_7_1'
fs={s:w/f'seed{s}'/cid/'model.pdb' for s in (46,60)}
res=metrics(read(fs[46])[0],read(fs[60])[0])[0]
D=w/'seed60-backup-preflight';D.mkdir(exist_ok=True)
template=w/'seed46-backup-preflight/graft46.py'
s=template.read_text().replace("out=r/'N182-seed46'","out=r/'N182-seed60'").replace('for seed in [46]','for seed in [60]').replace('/seed46/','/seed60/')
g=D/'graft60.py';g.write_text(s)
with (D/'graft60.log').open('w') as log:subprocess.run([sys.executable,str(g)],stdout=log,stderr=subprocess.STDOUT,check=True,cwd=D)
stats=[]
for k,f in fs.items():
 m=ps.get_structure('a',f)[0];r=list(m['A'])[-1]['C'].coord
 kdir=w/f'seed{k}-backup-preflight'
 d=json.loads((kdir/f'N182-seed{k}/summary.json').read_text())[0]
 a,h,c=read(f)
 _,h0,c0=read(w/f'seed{k}'/pid/'model.pdb')
 stats.append(dict(seed=k,compatible_glycan_conformers=d['target_and_binder_compatible'],min_glycan_distance_A=d['binder_min_A'],C_terminal_to_binder_A=float(np.linalg.norm(np.array([a.coord for a in m['D'].get_atoms() if a.element!='H'])-r,axis=1).min()),hydrophobic_SASA_pct=h,hydrophobic_SASA_parent_pct=h0,hard_clashes=c))
pre=json.loads((w/'seed46-backup-preflight/local-preflight.json').read_text())
j=json.loads((w/'registry.json').read_text());sco={seed:{r['candidate']:r['ipsae_min'] for r in j if r['seed']==seed} for seed in (46,60)}
advance=res['target_core_rmsd_A']<=3 and res['binder_pose_rmsd_A']<=3 and res['contact_jaccard']>=.60 and all(d['hard_clashes']==0 and d['compatible_glycan_conformers']>0 for d in stats) and all(v['exact_high_coverage']==0 for v in pre['reference_search'].values())
plan=dict(candidate=cid,seed_scores=sco,epitope_pose=res,properties=stats,official_novelty='unverified',decision='independent_draft_backup' if advance else 'internal_only',replace_primary=False)
(w/'seed60-decision.json').write_text(json.dumps(plan,indent=2));print(json.dumps(plan,indent=2))
