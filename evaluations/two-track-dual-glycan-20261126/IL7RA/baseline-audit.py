import csv,json,hashlib
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
here=Path(__file__).resolve().parent
project=here.parents[2]
legacy=project/'evaluations/two-track-protocol-scaffold-20261125'
parser=PDBParser(QUIET=True)
def patch(a,b):
    a0,b0=a.mean(0),b.mean(0)
    u,_,v=np.linalg.svd((b-b0).T@(a-a0))
    r=u@np.diag([1,1,np.linalg.det(u@v)])@v
    t=a0-b0@r
    return r,t,float(np.sqrt(((a-b@r-t)**2).sum(1).mean()))
def xyz(entity):
    return np.array([a.coord for a in entity.get_atoms() if a.element not in ('H','D')])
path=legacy/'evidence/draft-family-review.tsv'
sources={x.split('\t')[0]:project/x.split('\t')[11].strip() for x in path.read_text().splitlines()[1:] if len(x.split('\t'))>11}
p=project/'submissions/IL7RA/20261125_v09/sequences.csv'
ids=[r['name'] for r in csv.DictReader(p.open())]
data={}
for name in ids:
    path=sources[name].parent/'model.pdb'
    b=parser.get_structure(name,path)[0]
    d=xyz(b['D'])
    mo={}
    for pdb, chain, sugars in [('3DI3','B',[(151,'C',None),(65,'D',None),(49,'E',None)]),
                               ('3UP1','B',[(153,'B','NGA')])]:
        src=here/'route-a/public'/f'{pdb}.pdb'
        ref=parser.get_structure(pdb,src)[0]
        keys=[i for i in range(110,186) if i not in (118,131,132,133,162) and i in ref[chain] and i in b['A']
              and 'CA' in ref[chain][i] and 'CA' in b['A'][i] and ref[chain][i].resname==b['A'][i].resname]
        r,t,fit=patch(np.asarray([b['A'][i]['CA'].coord for i in keys]),np.asarray([ref[chain][i]['CA'].coord for i in keys]))
        checks={}
        for site,c,res in sugars:
            g=xyz(ref[c]) if res is None else np.vstack([xyz(x) for x in ref[c] if x.resname==res])
            dist=cdist(g@r+t,d)
            checks[str(site)]={'min_A':float(dist.min()),'pairs_under_2A':int((dist<2).sum())}
        mo[pdb]={'core_rmsd_A':fit,'matched_CA':len(keys),'sugars':checks,'PDB_SHA256':hashlib.sha256(src.read_bytes()).hexdigest()}
    data[name]={'source':str(path),'source_SHA256':hashlib.sha256(path.read_bytes()).hexdigest(),'observed_sugar_geometry':mo,
                'attachment_A':{str(i):float(cdist(d,[b['A'][i-20]['ND2'].coord]).min()) for i in (49,65,151,182,232,233)}}
(here/'baseline-glycan-audit.json').write_text(json.dumps({'geometry':'rigid projection, observed sugars tested independently, occupancy conditional on source','candidates':data},indent=2)+'\n')
for k,v in data.items():print(k,round(v['observed_sugar_geometry']['3DI3']['sugars']['151']['min_A'],2),round(v['observed_sugar_geometry']['3UP1']['sugars']['153']['min_A'],2))
