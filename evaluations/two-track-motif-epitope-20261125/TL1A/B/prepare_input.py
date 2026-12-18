#!/usr/bin/env python3
import itertools,json,runpy,hashlib
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import Select,PDBIO,PDBParser
from Bio.SeqUtils import seq1

work=Path(__file__).resolve().parent
evaluations=work.parents[2]
bridge=evaluations/'two-track-calibration-20261125/bridge/review.py'
io=runpy.run_path(str(bridge))
source_root=evaluations/'two-track-calibration-20261125/TL1A-interface/inference'
paths=[source_root/f'seed{s}/tl_prospective_fixed_2/model.pdb' for s in (62,61)]
pdb=PDBParser(QUIET=True)
models=[pdb.get_structure(str(i),p) for i,p in enumerate(paths)]
fit=io['pose'](*[io['context']['read'](p)[0] for p in paths])
assert fit['pose_pass'], fit
positions=list(range(53,62))
def hs(res):return [a.coord for a in res if a.element not in ('H','D')]
def pairs(s, order):
    rows=[]
    for cid,canonical in zip('ABC',order):
        target=list(s[cid]); t=np.concatenate([hs(r) for r in target])
        lab=np.repeat([r.id[1] for r in target],[len(hs(r)) for r in target])
        for n in positions:
            bb=hs(s['D'][n])
            for rr in sorted(set(lab[np.where((cdist(bb,t)<4.5).any(0))[0]])):
                rows.append((canonical,int(rr),n))
    return set(rows)
p=pairs(models[0][0],'ABC')&pairs(models[1][0],fit['map'])
support={c:len({r for l,r,n in p if l==c}) for c in 'ABC'}
assert support=={'A':8,'B':0,'C':6},support
class Crop(Select):
    def accept_residue(self, r):
        c=r.parent.id
        return ((c in 'ABC' and r.id[0]==' ' and 17<=r.id[1]<=180)
                or (c=='D' and r.id[0]==' ' and r.id[1] in positions))
    def accept_atom(self,a):return a.element not in ('H','D')
out=work/'target-and-motif.pdb'
drawer=PDBIO();drawer.set_structure(models[0]);drawer.save(str(out),Crop())
check=pdb.get_structure('trimmed',out)[0]
assert [len(check[c]) for c in 'ABCD']==[164]*3+[9]
assert [r.id[1] for r in check['D']]==positions
assert all(r.has_id(a) for r in check['D'] for a in ('N','CA','C','O'))
assert min(nr for c,nr,n in p)>=17
records={};maps={}
for label,nterm in (('motif_early',47),('motif_late',57)):
    cterm=80-nterm-len(positions)
    assert cterm>0
    contig=f'{nterm}-{nterm},D53-61,{cterm}-{cterm},/0,A17-180,/0,B17-180,/0,C17-180'
    records[label]=dict(input=str(out),contig=contig,select_fixed_atoms=True,
       select_hotspots={'A51':'CB','A56':'CB','C117':'OH','C148':'OG'},infer_ori_strategy='hotspots')
    # Keep motif geometry fixed relative to all three frozen input chains.
    maps[label]=[i+nterm+1 for i in range(len(positions))]
data={'schema':'TL1A two-protomer contact motif v1','source_seeds':[62,61],
    'source_paths':[str(p) for p in paths],'chain_equivalence_seed61_to_seed62':fit['map'],
    'source_pose_rmsd_A':fit['binder_pose_rmsd_A'],'source_jaccard':fit['contact_jaccard'],
    'source_motif_positions':positions,'source_motif_sequence':''.join(seq1(check['D'][k].resname) for k in positions),
    'paired_source_contact_count_4p5A':len(p),'paired_target_residue_contacts_by_chain':support,
    'paired_source_contacts':sorted(p),'target_CAlpha_per_protomer':164,
    'target_model_indices':[17,180],'binder_motif_positions_in_products':maps,
    'target_numbering':'full-length assay sequence segment, local indices. UniProt O95150 follows local index +71 after verification.',
    'output_model_numbering':'contig outputs renumber binder and target chains. Audit by lengths, sequence and all physically valid target permutations.',
    'tool':'locally pinned all-atom RFD3','samples_per_specification':1,
    'local_score_profile':'history','screen_seed':64,'holdout_seeds':[65,66]}
(work/'design.json').write_text(json.dumps(records,indent=2)+'\n')
(work/'motif-audit.json').write_text(json.dumps(data,indent=2)+'\n')
