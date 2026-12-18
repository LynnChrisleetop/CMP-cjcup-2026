from pathlib import Path
import importlib.util
import json,sys
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

r=Path(__file__).resolve().parent
ev=r.parents[1]
archive=ev/'two-track-dual-glycan-20261126/IL7RA/route-a'
sys.path.insert(0,str(ev/'two-track-calibration-20261125/independent'))
from screen import physical_summary
spec=importlib.util.spec_from_file_location('glycan_check',r/'glycan-check.py')
glycan=importlib.util.module_from_spec(spec)
spec.loader.exec_module(glycan)
P=PDBParser(QUIET=True)
def read(p):return json.loads(p.read_text())
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def common(x,y):return len(x&y)/max(1,len(x|y))
def xyz(r):return glycan.array(r.get_atoms())
reference=read(archive/'surface-audit.json')
old=read(ev/'two-track-surface-direction-20261126/IL7RA/whole-binder-audit.json')['successful']
prior=[set(v) for v in reference['prior_footprints'].values()]
prior.extend(set(q['footprint']) for q in old)
prior_axes=[np.array(q['orientation_axis']) for q in old]
frames={f.stem:P.get_structure(f.stem,f)[0]['A'] for f in (archive/'conformers').glob('*.pdb')}
control='il7_long_design_7_1'
official=(ev/'two-track-calibration-20261125/bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1]
def audit(path,chain,plan):
    m=P.get_structure('pred',path)[0]
    rec,b=m['A'],m[chain]
    assert ''.join(seq1(x.resname) for x in rec)==official
    assert [x.id[1] for x in rec]==list(range(1,220))
    source=Path(plan['target'])
    home=P.get_structure('start',source)[0]['A']
    sup=plan['design_support']
    index=sup['patch']['anchors_uniprot']
    groups=[set(x) for x in sup['patch']['contact_clusters']]
    core=list(range(30,101) if sup['patch']['domain']=='D1' else range(130,206))
    shape=xyz(b)
    u,t=glycan.fit(np.array([rec[i-20]['CA'].coord for i in core]),np.array([home[i-20]['CA'].coord for i in core]))
    h=shape@u+t
    anchor_center=np.vstack([home[i-20]['CA'].coord for i in index]).mean(0)
    orientation=np.array([x['CA'].coord for x in b]).mean(0)@u+t-anchor_center
    orientation/=np.linalg.norm(orientation)
    dirs=[float(orientation.dot(x)) for x in prior_axes]
    positive=list()
    conformer={}
    for name,frame in dict(observed=rec,**frames).items():
        trans,offset=glycan.fit(np.array([rec[i-20]['CA'].coord for i in core]),np.array([frame[i-20]['CA'].coord for i in core]))
        moved=shape@trans+offset
        hit={i for i in index if glycan.closest(moved,xyz(frame[i-20]))<=5}
        mind=glycan.closest(moved,xyz(frame))
        gate=len(hit)>=3 and all(hit&grp for grp in groups) and mind>=1.5
        conformer[name]=dict(anchors_hit=sorted(hit),minimum_atom_distance_A=mind,passed=gate)
        if gate:positive.append(name)
    auxiliary={}
    for ref,ref_chain,offset in [('3DI3','B',20),('3UP1','A',20),('3UP1','B',20),('5J11','B',0)]:
        public=P.get_structure(ref,archive/'public'/f'{ref}.pdb')[0][ref_chain]
        shared=[i for i in core if i-offset in public and 'CA' in public[i-offset] and public[i-offset].resname==rec[i-20].resname]
        assert len(shared)>=30,(ref,chain,len(shared))
        rt,tx=glycan.fit(np.array([rec[i-20]['CA'].coord for i in shared]),np.array([public[i-offset]['CA'].coord for i in shared]))
        displaced=shape@rt+tx
        anchors={i for i in index if i-offset in public and public[i-offset].resname==rec[i-20].resname and glycan.closest(displaced,xyz(public[i-offset]))<=5}
        min_d=glycan.closest(displaced,xyz(public))
        auxiliary[f'{ref}_{ref_chain}']=dict(matched_core_count=len(shared),anchor_hits=sorted(anchors),minimum_atom_distance_A=min_d,
             overlap=min_d<1.5,retained_two_anchor_groups=all(anchors&grp for grp in groups))
    auxiliary_pass=all(not a['overlap'] for a in auxiliary.values()) and sum(a['retained_two_anchor_groups'] for a in auxiliary.values())>=2
    footprint={i+20 for i in range(1,220) if glycan.closest(shape,xyz(rec[i]))<4.5}
    j=max(common(footprint,p) for p in prior)
    geo,_=physical_summary([rec],b)
    sugar=glycan.audit(path,chain)
    sugar_pass=all(w['n151_resolved_min_binder_A']>=2 and w['n182_compatible_conformations']>=3 and w['n182_compatible_conformations']>=.5*w['n182_available_conformations'] and w['tag_anchor_min_A']>=12 for w in sugar.values())
    gate=conformer['observed']['passed'] and len(positive)>=4 and geo['target_residues']>=4 and geo['binder_residues']>=4 and geo['binder_backbone_burial_A2']>=80 and j<=.20 and max(dirs)<=.90 and sugar_pass and auxiliary_pass
    return dict(geometry=geo,conformer=conformer,experimental_conformers=auxiliary,experimental_conformer_gate=auxiliary_pass,footprint=sorted(footprint),nearest_prior_footprint_J=j,prior_approach_max_cosine=max(dirs),dual_glycan=sugar,dual_glycan_pass=sugar_pass,passed=gate,alignment_core_uniprot=core)

if __name__=='__main__':
    rows=[]
    panel=[]
    for work in sorted(r.glob('route-*')):
        plan=read(work/'plan.json')
        for raw in read(work/'completed.json'):
            observation=audit(raw['source'],'B',plan)
            rows.append(dict(**raw,**observation))
            if observation['passed']:
                panel.append(dict(**raw,role='independent joint design',own_design=True,parent=control,
                                  binder_chain='B',target_output_to_canonical={'A':'A'},
                                  alignment_core_uniprot=observation['alignment_core_uniprot'],
                                  footprint=observation['footprint'],design_plan=str(work/'plan.json')))
    write(r/'generation-geometry.json',rows)
    write(r/'panel.json',panel)
