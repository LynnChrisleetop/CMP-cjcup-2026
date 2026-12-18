from pathlib import Path
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import json,numpy as np,shutil,itertools,subprocess
e=Path.cwd();old=e/'tl1a-rfd4-comparison-20261125';w=e/'tl1a-rfd4-confirmed-face-20261125'
w.mkdir(exist_ok=True)
ps=PDBParser(QUIET=True)
refs=[e/'two-track-surface-followup-20261125/TL1A/refold/seed56/tl_prospective_fixed_2/model.pdb',e/'two-track-symmetry-review-20261125/TL1A/refold/seed59/tl_prospective_fixed_2/model.pdb']
m=[ps.get_structure(str(i),f)[0] for i,f in enumerate(refs)]
def contacts(x):
 b=[r['CA'].coord for r in x['D']]
 return {c:cdist([r['CA'].coord for r in x[c]],b).min(axis=1) for c in 'ABC'}
a,b=map(contacts,m)
best=(-1,None)
for perm in itertools.permutations('ABC'):
 score=sum(np.logical_and(a[c]<8,b[z]<8).sum() for c,z in zip('ABC',perm))
 if score>best[0]:best=score,perm
pol={c:np.maximum(a[c],b[z]) for c,z in zip('ABC',best[1])}
# The three protomers have the same sequence. Transfer the strongest occupied
# protomer's logical residue indices to chain A of the unchanged input.
c=max(pol,key=lambda c:int((pol[c]<8).sum()))
i=sorted((k+1 for k,z in enumerate(pol[c]) if z<8 and 17<=k+1<=180 and abs(k+1-62)>3),key=lambda i:pol[c][i-1])[:4]
assert len(i)==4
s=(old/'rfd4-input-cif.yaml').read_text();idx=s.index('    C_HOT:')
s=s[:idx]+'    C_HOT:\n      true:\n'+''.join(f'        - {{select: "sel(\'A/*/{k}/CB\')"}}\n' for k in i if m[0][c][list(m[0][c])[k-1].id].resname!='GLY')
# Use CA for glycine so every selected residue is represented.
for k in i:
 if list(m[0][c])[k-1].resname=='GLY':s+=f'        - {{select: "sel(\'A/*/{k}/CA\')"}}\n'
(w/'rfd4-input.yaml').write_text(s)
(w/'anchor-audit.json').write_text(json.dumps(dict(generation_face='parent_supported',basis=[str(f) for f in refs],parent_protomer56=c,cycle_map=(''.join(best[1])),hotspots_model_index=i,hotspots_UniProt=[71+k for k in i],distances_max_of_seed56_59=[float(pol[c][k-1]) for k in i],interpretation='new conditioning, separate from original matched RFD3 versus RFD4 panel'),indent=2))
shutil.copy2(refs[-1],w/'reference.pdb')
for k in ('anchor-consensus.json','screen.py','integrate-rfd4.py','evaluate-arm.py'):shutil.copy2(old/k,w/k)
proto=json.loads((old/'protocol.json').read_text());proto['target_patches']={'altpatch':{'uniprot':[71+k for k in i]}}
(w/'protocol.json').write_text(json.dumps(proto,indent=2))
arm=w/'rfd4_arm';d=arm/'ESM';d.mkdir(parents=True,exist_ok=True)
shutil.copy2(old/'rfd4_arm/arm.json',arm/'arm.json')
for k in ('predict.py','fold-only.py'):shutil.copy2(old/'rfd4_arm/ESM'/k,d/k)
shutil.copytree(old/'rfd4_arm/ESM/inputs',d/'inputs',dirs_exist_ok=True)
for name in ('rfd4-reuse','rfd4-weights'):
 f=w/name
 if not f.exists():f.symlink_to(old/name,target_is_directory=True)
launcher="""set -euo pipefail
pid=$(cat ../il7ra-independent-pilot-20261125/worker.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 15; done
export HF_HOME="$PWD/hf-cache" OMP_NUM_THREADS=4
timeout 1200 "$PWD/rfd4-reuse/bin/rfd4-generate" hf_ckpt_path="$PWD/rfd4-weights" inference_experiment=quickstart inputs="$PWD/rfd4-input.yaml" out_dir="$PWD/rfd4-design" num_replicates=4
touch RFD4_GENERATION_OK
"""
(w/'launch.sh').write_text(launcher)
if not (w/'rfd4-generation.pid').exists():
 with (w/'generation.log').open('w') as log:
  j=subprocess.Popen(['bash','launch.sh'],cwd=w,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
 (w/'rfd4-generation.pid').write_text(str(j.pid))
 with (w/'evaluate.log').open('w') as log:
  j=subprocess.Popen(['/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python','-u','evaluate-arm.py','rfd4'],cwd=w,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
 (w/'rfd4-evaluate.pid').write_text(str(j.pid))
print(i)
