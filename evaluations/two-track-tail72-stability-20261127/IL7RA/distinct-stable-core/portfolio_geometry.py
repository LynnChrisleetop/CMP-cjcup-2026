import hashlib,importlib.util,json,sys
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser,MMCIFParser,PDBIO
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

r=Path(__file__).resolve().parent
ev=r.parents[2]
cal=ev/'two-track-calibration-20261125'
archive=cal/'independent/IL7RA'
prior=ev/'two-track-dual-glycan-20261126/IL7RA/route-a'
surf=cal/'IL7RA-surface'
sys.path.insert(0,str(cal/'independent'))
from screen import physical_summary,similarity,ca,aligner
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
def residue_map(target_sequence, observed):
    observed_seq=seq(observed)
    aligned=aligner.align(target_sequence,observed_seq)[0]
    pairs={i:j for (lo,hi),(lo2,hi2) in zip(*aligned.aligned)
                for i,j in zip(range(lo,hi),range(lo2,hi2))}
    assert len(pairs)==len(observed), (len(pairs),len(observed))
    mismatch=[(i+21,target_sequence[i],observed_seq[j]) for i,j in pairs.items() if target_sequence[i]!=observed_seq[j]]
    assert mismatch in ([],[(66,'I','T')]),mismatch
    if mismatch: print('excluded target-wildtype alignment mismatch',mismatch)
    return {i:j for i,j in pairs.items() if target_sequence[i]==observed_seq[j]}

def reference_path(entry):
    return r/'coordinates'/f"{entry['id']}.pdb"

def prepare_reference(entry):
    inp=load(entry['native'])
    binder=inp[entry['native_binder_chain']].copy()
    binder.detach_parent()
    # BoltzGen inverse-fold CIFs serialize unresolved side chains as
    # occupancy-1 atoms at the exact origin. Preserve native source and
    # remove only this repeated placeholder from geometry projections.
    placeholders=[a for a in binder.get_atoms() if a.name not in {'N','CA','C','O'} and np.all(a.coord==0)]
    if len(placeholders)>=4:
        for atom in placeholders: atom.parent.detach_child(atom.id)
    if entry.get('template_binder_pdb'):
        model=load(entry['template_binder_pdb'])
        rt,t=glycan.fit(ca(binder),ca(model['D']))
        convert=model.copy()
        convert.detach_child('D')
    else:
        targets=[chain for chain in inp if chain.id!=entry['native_binder_chain'] and len(chain)>100]
        assert len(targets)==1,(entry['id'],[(c.id,len(c)) for c in inp])
        target=targets[0]
        if seq(target)==official:
            # Store the native full-target coordinates unaltered.
            convert=inp.copy()
            convert.detach_child(entry['native_binder_chain'])
            convert[target.id].id='A'
            rt=np.eye(3)
            t=np.zeros(3)
        else:
            indices=residue_map(official,target)
            core=[j-21 for j in entry['alignment_core_uniprot'] if j-21 in indices]
            assert len(core)>=30,entry['id']
            obs=ca(target)
            rt,t=glycan.fit(np.array([obs[indices[j]] for j in core]),ca(cons['A'])[core])
            convert=cons.copy()
    binder.id='D'
    for atom in binder.get_atoms():atom.coord=atom.coord@rt+t
    assert seq(binder)==entry['sequence']
    convert.add(binder)
    assert seq(convert['A'])==official
    out=reference_path(entry)
    out.parent.mkdir(exist_ok=True)
    io=PDBIO()
    io.set_structure(convert)
    io.save(str(out))
    return out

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

def archive_entries():
    candidates=read(archive/'geometry.json')
    fold=read(archive/'fold-only/results.json')
    order=['design_2_0','design_0_0','design_0_1','design_3_0']
    entries=[]
    for key in order:
        v=next(x for x in candidates if x['id']=='il7ra_c25_boltz_'+key)
        a=plans['verified-face']
        e=dict(id=v['id'],sequence=v['sequence'],native=v['source'],native_binder_chain=v['binder_chain'],
               alignment_core_uniprot=a['alignment_core_uniprot'],groups=a['zones_uniprot'],
               family='c25_'+key.rsplit('_',1)[0],cohort='archive',previous_fold=fold[v['id']])
        entries.append(e)
    for name in ['cd0a32856a','be85b3b0c9']:
        cid=f'il7_independent_surface_{name}'
        a=plans['verified-face']
        ff=read(surf/'fold-paper/results.json')[cid]
        reference=surf/'inference/seed62/il7_boltz_independent_design_3_0/model.pdb'
        entries.append(dict(id=cid,sequence=read(surf/'panel.json')[cid],native=ff['prediction_path'],
          template_binder_pdb=str(reference),native_binder_chain='A',alignment_core_uniprot=a['alignment_core_uniprot'],
          groups=a['zones_uniprot'],family='existing-boltz-3',cohort='archive-property',previous_fold=ff))
    return entries

def evaluate(entry):
    p=prepare_reference(entry)
    f=audit(p,'D',entry['groups'],entry['alignment_core_uniprot'])
    return dict(**entry,**f,source=str(p),source_sha256=sha(p),binder_chain='D',target_output_to_canonical={'A':'A'},own_design=True,
                sequence_sha256=hashlib.sha256(entry['sequence'].encode()).hexdigest())

if __name__=='__main__' and '--archive' in sys.argv:
    result=[evaluate(x) for x in archive_entries()]
    save(r/'archival-audit.json',result)
    for x in result:
        print(x['id'],x['geometry_pass'],x['probe_frames']['raw']['hits'],x['raw_hard_overlaps'],x['multi_conformer_support'],x['dual_glycan_pass'])
