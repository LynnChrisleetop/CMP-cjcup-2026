from pathlib import Path
import json,numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
e=Path.cwd().parent
a=e/'tl1a-trisol-holdout-20261123'
s=e/'tl1a-solublempnn-surface-20261123/contact_retained'
g=e/'tl1a-i79t-recurrent-interface-20261123/contact_retained/ESM'
rows=[]
for sid,base in [('tl_i79t_contact_53A',g),('tl_solmpnn_a11e_a14r',s/'ESM')]:
 for seed in [46,47,52,53]:
  root=a if seed==53 else (s/'a100_seed52' if seed==52 and base==g else base)
  f=root/f'seed{seed}'/sid
  m=np.load(f/'confidence-native.npz')['pae_angstrom']
  st=PDBParser(QUIET=True).get_structure('s',f/'model.pdb')[0]
  chains=[]
  for i,c in enumerate('ABC'):
   ix=slice(i*180,(i+1)*180)
   ds=cdist([r['CA'].coord for r in st[c]],[r['CA'].coord for r in st['D']])
   sides=[]
   for direction,P,D in [('target_to_binder',m[ix,540:],ds),('binder_to_target',m[540:,ix],ds.T)]:
    valid=P<10;n=valid.sum(1);d=np.maximum(1,1.24*np.cbrt(np.maximum(n,19)-15)-1.8)
    u=(valid/(1+(P/d[:,None])**2)).sum(1)/np.maximum(n,1)
    k=int(u.argmax());contacts=D<8
    sides.append(dict(direction=direction,score=float(u[k]),winning_anchor=k+1,winning_row_pae_lt10=int(n[k]),winning_row_contacts=int(contacts[k].sum()),contact_pae_median=float(np.median(P[contacts])) if contacts.any() else None))
   chains.append(dict(chain=c,pair_min=min(z['score'] for z in sides),contacts=int((ds<8).sum()),directions=sides))
  rows.append(dict(id=sid,seed=seed,best=max(chains,key=lambda c:c['pair_min']),chains=chains))
Path('direction-audit.json').write_text(json.dumps(rows,indent=2))
for r in rows:print(r['id'],r['seed'],r['best'])
