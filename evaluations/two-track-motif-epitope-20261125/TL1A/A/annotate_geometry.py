from pathlib import Path
import json
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

w=Path(__file__).resolve().parent
measure=ShrakeRupley(n_points=50)
pdb=PDBParser(QUIET=True)
def geometry(m):
    c=m.copy()
    for chain in c:
        for residue in chain:
            for a in list(residue):
                if a.element in ('H','D'):
                    residue.detach_child(a.id)
    t=c.copy();t.detach_child('D')
    d=c['D'].copy()
    measure.compute(t)
    measure.compute(d)
    measure.compute(c)
    bound={n:sum(a.sasa for a in c[n].get_atoms()) for n in 'ABCD'}
    buried={n:sum(a.sasa for a in t[n].get_atoms()) - bound[n] for n in 'ABC'}
    buried['binder']=sum(a.sasa for a in d.get_atoms())-bound['D']
    hit=set()
    a=list(d.get_atoms())
    for ch in 'ABC':
        b=list(t[ch].get_atoms())
        mat=cdist([x.coord for x in a],[x.coord for x in b])
        hit.update((ch,int(b[y].parent.id[1]),int(a[x].parent.id[1])) for x,y in zip(*np.where(mat<4.5)))
    return buried,hit

summary=[]
for name in ['fixed_2','a53e','a53q','followup_1']:
    raw=pdb.get_structure('raw',w/f'{name}-raw.pdb')[0]
    ra,rs=geometry(raw)
    variants=[]
    for mode in ['raw','repack','backbone']:
        m=pdb.get_structure(mode,w/f'{name}-{mode}.pdb')[0]
        t,h=geometry(m)
        move=lambda chain,i,at:float(np.linalg.norm(m[chain][i][at].coord-raw[chain][i][at].coord))
        v={'mode':mode,'buried_area_A2':t,
           'contact_pairs_4p5_A':{c:sum(1 for ch,*_ in h if ch==c) for c in 'ABC'},
           'contact_jaccard_to_raw':len(h&rs)/len(h|rs),
           'C117_OH_shift_A':move('C',117,'OH'),'D55_CB_shift_A':move('D',55,'CB'),
           'siteC117_Ca_shift_A':move('C',117,'CA'),'siteD55_Ca_shift_A':move('D',55,'CA')}
        variants.append(v)
    summary.append({'candidate':name,'geometry':variants})
(w/'geometry-diagnosis.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
for a in summary:
    for b in a['geometry']:
        print(a['candidate'],b['mode'],f"OH={b['C117_OH_shift_A']:.3f}",f"CB={b['D55_CB_shift_A']:.3f}",f"J={b['contact_jaccard_to_raw']:.3f}",b['contact_pairs_4p5_A'])
