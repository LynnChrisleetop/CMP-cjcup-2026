from pathlib import Path
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
import csv,json
import numpy as np

w=Path(__file__).resolve().parent
e=w.parents[1]
project=e.parent
first=e/'two-track-paired-codesign-20261126/TL1A/history/inference'
second=e/'two-track-portfolio-20261126/TL1A/archive-complex/inference'
inputs={
 'fixed2':('tl_prospective_fixed_2',[first/f'seed{i}' for i in (80,84)]),
 'tail72':('tl_dualmotif69_2_variant1_tail72',[first/f'seed{i}' for i in (81,84)]),
 'alt80':('alt80_design_3_0',[second/f'seed{i}' for i in (86,87)]),
}
explicit_protection={'fixed2':{31,53,55},'tail72':set(range(21,26))|set(range(52,61))|{30,47,64},'alt80':{60,78}}
pdb=PDBParser(QUIET=True)
reg={x['candidate_id']:x for x in csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t')}
raw={}
for family,(cid,dirs) in inputs.items():
 row=reg[cid]
 observations=[]
 seq=row['sequence']
 for directory in dirs:
    file=directory/cid/'model.pdb'
    model=pdb.get_structure('x',file)[0]
    assert ''.join(seq1(r.resname) for r in model['D'])==seq
    copy=model['D'].copy()
    for a in list(copy.get_atoms()):
        if a.element in ('H','D'):a.parent.detach_child(a.id)
    ShrakeRupley(n_points=100).compute(copy)
    tether=np.array([a.coord for ch in 'ABC' for a in model[ch].get_atoms() if a.element not in ('H','D')])
    sites={}
    for r in copy:
        index=r.id[1]
        extent=np.array([a.coord for a in r.get_atoms()])
        side=[a for a in r if a.name not in ('N','CA','C','O')]
        ap=sum(float(a.sasa) for a in side if a.element in ('C','S'))
        total=sum(float(a.sasa) for a in side)
        sites[index]=dict(aa=seq1(r.resname),sasa_C_S=ap,sasa_sidechain=total,clearance_A=float(cdist(extent,tether).min()))
    observations.append(dict(source=str(file.relative_to(project)),sites=sites))
 sites=[]
 for index in range(5,len(seq)-3):
    if index in explicit_protection[family] or seq[index-1] not in 'AVILMFWY':continue
    entries=[r['sites'][index] for r in observations]
    if min(x['clearance_A'] for x in entries)<7.:continue
    ap=[x['sasa_C_S'] for x in entries]
    sites.append(dict(position=index,aa=seq[index-1],min_sasa_A2=min(ap),average_sasa_A2=float(np.mean(ap)),
                      min_clearance_A=min(x['clearance_A'] for x in entries)))
 candidates=sorted(sites,key=lambda t:(-t['min_sasa_A2'], -t['average_sasa_A2']))[:10]
 print(family,candidates,flush=True)
 raw[family]=dict(parent=cid,locked_sites=sorted(explicit_protection[family]),original=seq,models=observations,cpu_top=candidates)
(w/'ensemble-site-audit.json').write_text(json.dumps(raw,indent=2)+'\n')
