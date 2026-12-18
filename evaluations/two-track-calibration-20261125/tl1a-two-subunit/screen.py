import csv, hashlib, itertools, json, math, re, sys
from pathlib import Path
import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.ccealign import run_cealign
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

root=Path(__file__).resolve().parent
evaluation=root.parents[1]
project=evaluation.parent
archive=evaluation/'two-track-symmetry-review-20261125'
bridge=root.parent/'bridge'
pilot=evaluation/'il7ra-independent-pilot-20261125'
rfd=evaluation/'tl1a-rfd4-confirmed-face-20261125'
pdb=PDBParser(QUIET=True); cif=MMCIFParser(QUIET=True)
aligner=PairwiseAligner(match_score=2,mismatch_score=-5,open_gap_score=-9,extend_gap_score=-2)
sasa=ShrakeRupley(n_points=50)
backbone={'N','CA','C','O'}

def seq(chain):
    return ''.join(seq1(x.resname) for x in chain)

def ca(chain):
    return np.array([r['CA'].coord for r in chain],dtype=np.float64)

def fit(mobile, ref):
    a,b=mobile.mean(0),ref.mean(0)
    u,_,v=np.linalg.svd((mobile-a).T@(ref-b))
    r=u@np.diag([1,1,np.linalg.det(u@v)])@v
    t=b-a@r
    return r,t,float(np.sqrt(np.mean(((mobile@r+t-ref)**2).sum(1))))

def similarity(a,b):
    if len(a)==len(b):
        _,_,value=fit(a,b)
        if value<=2.0:
            return dict(aligned_fraction=1.0,rmsd_A=value)
    aa=a.tolist();bb=b.tolist()
    paths=run_cealign(aa,bb,8,30)
    candidates=[]
    for path in paths:
        i,j=path.path
        if len(i)<24:
            continue
        _,_,value=fit(a[i],b[j])
        candidates.append(dict(aligned_fraction=len(i)/max(len(a),len(b)),rmsd_A=value))
    if not candidates: return dict(aligned_fraction=0.,rmsd_A=None)
    return max(candidates,key=lambda r:(r['aligned_fraction']>=.80 and r['rmsd_A']<=2,
                                       r['aligned_fraction'],-r['rmsd_A']))

def split(model,target):
    designed=[chain for chain in model if 76<=len(chain)<=88]
    assert len(designed)==1, [len(chain) for chain in model]
    binder=designed[0]
    targets=[chain for chain in model if chain is not binder]
    assert len(targets)==(3 if target=='TL1A' else 1)
    return targets,binder

def physical_summary(targets,binder):
    def atoms(chains):
        return [(chain.id,i,a.coord) for chain in chains for i,res in enumerate(chain,1)
                for a in res if a.name in backbone]
    tar=atoms(targets); bind=atoms([binder])
    distances=cdist([a[2] for a in tar],[a[2] for a in bind])
    contact=set((tar[i][0],tar[i][1],bind[j][1]) for i,j in zip(*np.where(distances<=5.)))
    all_target=np.concatenate([ca(chain) for chain in targets])
    binder_ca=ca(binder)
    # Identical atom representation for designs and archived positives.
    def atoms_buried():
        # Shrake-Rupley surface calls use filtered copies with source coordinates preserved.
        complex=binder.get_parent().copy()
        wanted={c.id for c in targets}|{binder.id}
        for ch in list(complex):
            if ch.id not in wanted:
                complex.detach_child(ch.id)
                continue
            ref=binder if ch.id==binder.id else next(t for t in targets if t.id==ch.id)
            valid={res.id for res in ref}
            for res in list(ch):
                if res.id not in valid:
                    ch.detach_child(res.id)
                else:
                    for atom in list(res):
                        if atom.name not in backbone:res.detach_child(atom.id)
        iso=complex.copy()
        solo=iso[binder.id]
        for bid in list(iso.child_dict):
            if bid==binder.id:
                iso.detach_child(bid)
        sasa.compute(iso,level='M');sasa.compute(solo,level='C')
        sasa.compute(complex,level='C')
        return float(solo.sasa-complex[binder.id].sasa),float(iso.sasa-sum(complex[c.id].sasa for c in targets))
    bs,ts=atoms_buried()
    return dict(target_residues=len({(c,i) for c,i,_ in contact}),binder_residues=len({j for _,_,j in contact}),
                ca_pairs=int((cdist(all_target,binder_ca)<8).sum()),backbone_clashes=int((distances<1.5).sum()),
                binder_backbone_burial_A2=bs,target_backbone_burial_A2=ts),contact

def residue_map(target_sequence, observed):
    full=aligner.align(target_sequence,seq(observed))[0]
    observed_seq=seq(observed)
    indexes={}
    for (lo,hi),(lo2,hi2) in zip(*full.aligned):
        for i,j in zip(range(lo,hi),range(lo2,hi2)):
            if target_sequence[i]==observed_seq[j]:
                indexes[i]=j
    assert len(indexes)==len(observed), (len(indexes),len(observed))
    return indexes

def new_geometry(name):
    folder=root/name
    reference_lead='tl_prospective_fixed_2' if name=='TL1A' else 'il7_long_design_7_1'
    ctl=pdb.get_structure('p',archive/name/'refold/seed59'/reference_lead/'model.pdb')[0]
    target_seq=seq(ctl['A'])
    spec=json.loads((folder/'design.yaml').read_text())
    anchors=json.loads((folder/'conditioning.json').read_text())
    bind_ref_list=[]
    if name=='TL1A':
        bind_ref_list.extend((f,cif.get_structure('x',f)[0]) for f in
            sorted((rfd/'rfd4-normalized').glob('*.cif')))
    else:
        bind_ref_list.extend((f,cif.get_structure('x',f)[0]) for f in
            sorted((pilot/'outputs/intermediate_designs').glob('design_*.cif')))
    old_reference={str(f):ca(split(model,name)[1]) for f,model in bind_ref_list}
    for f in sorted((root.parent/'independent/TL1A/outputs/intermediate_designs').glob('*.cif')):
        old_reference[str(f)]=ca(split(cif.get_structure('x',f)[0],name)[1])
    old_reference[reference_lead]=ca(ctl['D'])
    known={r['sequence_sha256'] for r in csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t')}
    files=sorted((folder/'outputs/intermediate_designs_inverse_folded').glob('*.cif'))
    assert files,'no candidates'
    designs=[]; seen=set()
    floor=dict(TL1A=(7,5,8,120),IL7RA=(2,3,24,60))[name]
    for f in files:
        model=cif.get_structure(f.stem,f)[0]
        targets,binder=split(model,name)
        maps={c.id:residue_map(target_seq,c) for c in targets}
        if name=='TL1A':
            assert all(sorted(x)==list(range(16,180)) for x in maps.values()), [list(x)[:5] for x in maps.values()]
            assert binder.id=='A' and [chain.id for chain in targets]==list('BCD')
            # BoltzGen writes binder first, then input target chains in the original order.
            chain_labels={chain.id:label for chain,label in zip(targets,'ABC')}
            hot={('B',j) for j in anchors['structure_relative_anchor_indices']}
        else:
            chain_labels={targets[0].id:'A'}
            hot={(targets[0].id,int(i)) for i in spec['entities'][1]['file']['binding_types'][0]['chain']['binding'].split(',')}
        m,contact=physical_summary(targets,binder)
        binder_backbone=[a.coord for x in binder for a in x if a.name in backbone]
        anchor_hits=sum(int(cdist([a.coord for a in list(c)[i-1] if a.element!='H'],
                              binder_backbone).min()<=5.0) for c in targets for ch,i in hot if c.id==ch)
        secondary={('C',n) for n in anchors['secondary_structure_indices']}
        secondary_hits=len({(c,i) for c,i,_ in contact}&secondary)
        secondary_contacts=len({i for c,i,_ in contact if c=='C'})
        sequence=seq(binder)
        sequence_key=hashlib.sha256(sequence.encode()).hexdigest()
        chain_dist=max(float(np.linalg.norm(a['C'].coord-b['N'].coord)) for a,b in zip(binder,list(binder)[1:]))
        valid=(set(sequence)<=set('ACDEFGHIKLMNPQRSTVWY') and chain_dist<=1.8 and not m['backbone_clashes']
               and anchor_hits>0 and m['target_residues']>=floor[0] and m['binder_residues']>=floor[1]
               and m['ca_pairs']>=floor[2] and m['binder_backbone_burial_A2']>=floor[3]
               and secondary_hits>=1 and secondary_contacts>=2)
        duplicate=sequence_key in seen or sequence_key in known
        seen.add(sequence_key)
        backbone_id=f.stem.rsplit('_',1)[0]
        cid=f'{name.lower()}_c25_two_subunit_{f.stem}'
        coords=ca(binder)
        neighbors={k:similarity(coords,v) for k,v in old_reference.items()}
        family=next((k for k,v in neighbors.items() if v['aligned_fraction']>=.8 and v['rmsd_A']<=2),None)
        designs.append(dict(id=cid,sequence=sequence,sequence_sha256=sequence_key,source=str(f),
                            backbone=backbone_id,binder_chain=binder.id,
                            inferred_historical_family=family,nearest_support=neighbors,
                            target_map_model_to_coord=maps,target_output_to_canonical=chain_labels,anchor_contacts=anchor_hits,secondary_hits=secondary_hits,secondary_contacts=secondary_contacts,
                            max_peptide_CN_A=chain_dist,duplicate=duplicate,geometry_pass=bool(valid),**m,
                            potential_new_glycosylation_sequons=len(re.findall('N[^P][ST]',sequence)),
                            cysteines=sequence.count('C')))
    selected=[x for x in designs if x['geometry_pass'] and not x['duplicate']]
    for filename,data in [('geometry.json',designs),('selected.json',selected)]:
        (folder/filename).write_text(json.dumps(data,indent=2)+'\n')
    (folder/'geometry-protocol.json').write_text(json.dumps(dict(
        matching_atom_representation='backbone atoms only for coverage and BSA; all target heavy atoms to binder backbone for anchors',
        floors=dict(target_backbone_contacts=floor[0],binder_backbone_contacts=floor[1],CA_pairs=floor[2],
                    binder_backbone_burial_A2=floor[3]),fixed_before_new_scores=True,secondary_anchor_min=1,secondary_contacts_min=2,
        lineage='CE aligned fraction >=0.80 and C-alpha RMSD <=2 A, historical and within-pilot comparisons',
        source_archive='../../diagnostics/interface-archive-review.json'),indent=2)+chr(10))
    return designs,selected

if __name__=='__main__':
    name=sys.argv[1]
    a,b=new_geometry(name)
    print(name,json.dumps(dict(inputs=len(a),unique=sum(not x['duplicate'] for x in a),geometry_pass=len(b),
                              new_family_records=sum(x['inferred_historical_family'] is None for x in b))))
