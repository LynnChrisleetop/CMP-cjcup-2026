import hashlib,importlib.util,json,sys
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser,MMCIFParser,PDBIO
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

r=Path(__file__).resolve().parent
ev=r.parents[1]
cal=ev/'two-track-calibration-20261125'
archive=cal/'independent/IL7RA'
prior=ev/'two-track-dual-glycan-20261126/IL7RA/route-a'
surf=cal/'IL7RA-surface'
sys.path.insert(0,str(cal/'independent'))
from screen import physical_summary,residue_map,similarity,ca
P=PDBParser(QUIET=True)
C=MMCIFParser(QUIET=True)
spec=importlib.util.spec_from_file_location('glycan_check',r/'glycan-check.py')
glycan=importlib.util.module_from_spec(spec)
spec.loader.exec_module(glycan)
def read(p):return json.loads(p.read_text())
def save(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):
    p=Path(p)
    return (C if p.suffix=='.cif' else P).get_structure('x',p)[0]
def seq(c):return ''.join(seq1(x.resname) for x in c if 'CA' in x)
def xyz(c):return glycan.array(c.get_atoms())
plans=read(r/'generation-inputs.json')
cons=load(prior/'conformers/lead62.pdb')
official=seq(cons['A'])
assert len(official)==219
def audit(path,binder_chain,zones,core):
    m=load(path)
    t,b=m['A'],m[binder_chain]
    bb=xyz(b)
    assert seq(t)==official
    g,_=physical_summary([t],b)
    overlap=cdist(xyz(t),bb)
    footprint=[i+20 for i in range(1,220) if glycan.closest(xyz(t[i]),bb)<=4.5]
    ar={}
    for name,frame in {'raw':t,**{f.stem:load(f)['A'] for f in (prior/'conformers').glob('*.pdb')}}.items():
        rt,shift=glycan.fit(ca(t)[np.array(core)-21],ca(frame)[np.array(core)-21])
        moved=bb@rt+shift
        distances={i: glycan.closest(xyz(frame[i-20]),moved) for z in zones for i in z}
        passed={i for i,q in distances.items() if q<=5}
        ar[name]={'hits':sorted(passed),'nearest_by_anchor_A':distances,'both_groups':all(passed&set(z) for z in zones),
                  'min_heavy_A':glycan.closest(xyz(frame),moved)}
    sugars=glycan.audit(path,binder_chain)
    sugar_pass=all(a['n151_resolved_min_binder_A']>=2 and a['n182_compatible_conformations']>=3 and
                      a['n182_compatible_conformations']>=.5*a['n182_available_conformations'] and a['tag_anchor_min_A']>=12
                      for a in sugars.values())
    raw=ar['raw']
    support=sum(x['both_groups'] and len(x['hits'])>=3 and x['min_heavy_A']>=1.5 for k,x in ar.items() if k!='raw')
    gate=raw['both_groups'] and len(raw['hits'])>=3 and raw['min_heavy_A']>=1.5 and support>=3 and g['binder_residues']>=4 and g['binder_backbone_burial_A2']>=80 and sugar_pass
    return {'geometry':g,'raw_hard_overlaps':int((overlap<1.5).sum()),'probe_frames':ar,
            'multi_conformer_support':support,'footprint_uniprot':footprint,'dual_glycan':sugars,'dual_glycan_pass':sugar_pass,
            'geometry_pass':gate}

