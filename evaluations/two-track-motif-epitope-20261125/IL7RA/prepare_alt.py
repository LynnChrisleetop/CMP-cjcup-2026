import json
import hashlib
import re
from pathlib import Path

import numpy as np
from Bio.Data.PDBData import residue_sasa_scales
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

work = Path(__file__).resolve().parent
project = work.parents[2]
archive = project / 'evaluations/two-track-calibration-20261125'
bridge = archive / 'bridge/IL7RA/inputs'
active = archive / 'IL7RA-surface/inference'
parser = PDBParser(QUIET=True)
leads = ['il7_long_design_7_1', 'il7_boltz_independent_design_3_0',
         'il7_independent_surface_f847376e8d']
seeds = (61, 62, 63)

def read(path):
    return parser.get_structure(path.stem, path)[0]

def residues(chain):
    return [r for r in chain if r.id[0] == ' ' and 'CA' in r]

def sequence(chain):
    return ''.join(seq1(r.resname) for r in residues(chain))

def xyz(entity):
    return np.asarray([a.coord for a in entity.get_atoms() if a.element not in {'H','D'}])

def ca(items):
    return np.array([r['CA'].coord for r in items])

def footprint(receptor, partner, index_offset=0):
    partner_xyz = xyz(partner)
    return {r.id[1] + index_offset for r in residues(receptor)
            if cdist(xyz(r), partner_xyz).min() <= 4.5}

def get_rsa(chain, offset):
    copy = chain.copy()
    ShrakeRupley(n_points=120).compute(copy, level='R')
    scale = residue_sasa_scales['Wilke']
    return {r.id[1] + offset: min(1.5, r.sasa / scale[r.resname])
            for r in residues(copy) if r.resname in scale}

seq = ''.join((bridge/'target.fasta').read_text().splitlines()[1:])
assert len(seq) == 219
full = {}
known = {}
inputs = []
for seed in seeds:
    for cid in leads:
        p = active / f'seed{seed}' / cid / 'model.pdb'
        m = read(p)
        assert sequence(m['A']) == seq
        assert [r.id[1] for r in residues(m['A'])] == list(range(1,220))
        full[seed, cid] = m
        known[f'{cid}/{seed}'] = sorted(footprint(m['A'], m['D'], 20))
        inputs.append(p)
old = set().union(*(set(x) for x in known.values()))
reference = full[62, leads[0]]['A']
lead_models = [full[s,leads[0]]['A'] for s in seeds]
p3 = work/'public/3DI3.pdb'
p7 = work/'public/7OPB.pdb'
p3m, p7m = read(p3), read(p7)
public_receptors = ((p3m['B'],20), (p7m['A'],0))
public_scan = []
for receptor,offset in public_receptors:
    differences = []
    for r in residues(receptor):
        idx = r.id[1]+offset
        if not 21 <= idx <= 239:
            continue
        aa = seq1(r.resname)
        if aa != seq[idx-21]:
            differences.append([idx, aa, seq[idx-21]])
    public_scan.append(differences)
p7_partner = min((p7m[c] for c in 'DEF'), key=lambda c: cdist(xyz(p7m['A']), xyz(c)).min())
public_contacts = {
    '3DI3_native_IL7': sorted(footprint(p3m['B'],p3m['A'],20)),
    '7OPB_antagonist': sorted(footprint(p7m['A'],p7_partner)),
}
occupied = set()
for line in p3.read_text().splitlines():
    if line.startswith('LINK') and 'ND2 ASN B' in line and 'NAG' in line:
        occupied.add(int(line[22:26])+20)
sequons = {m.start()+21 for m in re.finditer(r'N[^P][ST]',seq)}
glyco_sites = sorted(occupied | sequons | {182})
assert all(seq[i-21] == 'N' for i in glyco_sites)
ref_res = {r.id[1]+20:r for r in residues(reference)}
rsa_tables = [get_rsa(c,20) for c in lead_models]
public_rsa = [get_rsa(c,off) for c,off in public_receptors]
current_ca = ca(list(ref_res.values()))
old_coords = ca([ref_res[i] for i in sorted(old)])
# Use minimum clearance across the archived main-line target conformers.
quality = {}
for i,r in ref_res.items():
    glyco_clear = []
    tag_clear = []
    for chain in lead_models:
        res = chain[i-20]
        glycans = [chain[x-20]['ND2'].coord for x in glyco_sites if 'ND2' in chain[x-20]]
        glyco_clear.append(cdist(xyz(res), np.array(glycans)).min())
        tag_clear.append(cdist(xyz(res), np.array([chain[219]['C'].coord])).min())
    quality[i] = dict(
        rsa_low=round(min(t[i] for t in rsa_tables),4),
        public_rsa_max=round(max([t[i] for t in public_rsa if i in t], default=0.),4),
        min_dist_glycan_attachment_A=round(min(glyco_clear),3),
        min_dist_tail_attachment_A=round(min(tag_clear),3),
        old_footprint_CA_distance_A=round(float(cdist([r['CA'].coord],old_coords).min()),3))
pool = [i for i,q in quality.items() if 136<=i<=217 and i not in old and q['rsa_low']>=.22
        and q['public_rsa_max']>=.18 and q['min_dist_glycan_attachment_A']>=10.
        and q['min_dist_tail_attachment_A']>=17. and q['old_footprint_CA_distance_A']>=11.]
patches=[]
for center in pool:
    neighbors = sorted([i for i in pool if np.linalg.norm(ref_res[i]['CA'].coord-ref_res[center]['CA'].coord)<=10.])
    if len(neighbors) < 4:
        continue
    # Wide, exposed anchor sets on the same local face. Favor distinctness, supported surface and spread.
    anchors=[center]
    for _ in range(3):
        remaining=[i for i in neighbors if i not in anchors and
                   min(float(np.linalg.norm(ref_res[i]['CA'].coord-ref_res[a]['CA'].coord))
                       for a in anchors)>=3.65]
        if not remaining: break
        anchors.append(max(remaining,key=lambda i: quality[i]['rsa_low']+
                           .01*min(25,quality[i]['min_dist_glycan_attachment_A'])))
    if len(anchors)!=4:
        continue
    score=sum(quality[i]['rsa_low'] for i in anchors)+.02*min(len(neighbors),9)
    patches.append(dict(center=center,anchors=sorted(anchors),neighbors=neighbors,score=round(score,4)))
patches.sort(key=lambda p:(-p['score'],p['center']))
assert patches, dict(qualifying_pool=pool)
winner=patches[0]
anchor=winner['anchors']
excluded = {i for i,q in quality.items() if i in old or q['old_footprint_CA_distance_A'] <5.5
            or q['min_dist_glycan_attachment_A']<6 or q['min_dist_tail_attachment_A']<9}
assert not (set(anchor)&excluded)
interface_core = [i for i in ref_res if 123<=i<=216]
target = reference.copy()
target.id='A'
audit=dict(
    full_construct='P16871-1 residues 21–239, query sequence verified',
    target_coordinate_source=str(active/'seed62'/leads[0]/'model.pdb'),
    numbering='UniProt = target A/BoltzGen specification residue + 20',
    archived_footprints_uniprot=known, old_footprint_union_uniprot=sorted(old),
    public_geometry={'3DI3': 'chain B mapped by DBREF, UniProt numbering +20',
                     '7OPB': f'chain A, nearest antagonist chain {p7_partner.id}',
                     'SURFACE-Bind':'P16871 page geometry context; no published binder sequence supplied'},
    public_contact_footprints_uniprot=public_contacts,
    experimental_sequence_differences=public_scan,
    public_3DI3_observed_glyco_links_uniprot=sorted(occupied),
    construct_sequons_uniprot=sorted(sequons), protected_glyco_positions_uniprot=glyco_sites,
    chosen_patch=winner, patch_candidates=patches[:15], anchors_uniprot=anchor,
    anchor_audit={i:quality[i] for i in anchor}, excluded_uniprot=sorted(excluded),
    alignment_core_uniprot=interface_core,
    gate={'min_target_residues':8,'min_anchor_residues':2,'minimum_heavy_overlap_A':1.5,
          'max_old_footprint_Jaccard':0.20,'min_alternate_core_CA_residues':50,
          'min_glycan_attachment_A':4.,'min_tail_attachment_A':5.},
    limits='Public receptor structures provide sequence/geometry context; reported attachment clearances are steric proxies, not glycoform or tag occupancy.',
    sources_sha256={str(p.relative_to(project)):hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in [bridge/'target.fasta',*inputs,p3,p7]},
)
(work/'alt-audit.json').write_text(json.dumps(audit,indent=2)+'\n')
io=PDBIO()
io.set_structure(target)
io.save(str(work/'target-full.pdb'))
btype=dict(id='A',binding=','.join(str(i-20) for i in anchor),
           not_binding=','.join(str(i-20) for i in sorted(excluded)))
d={'entities':[{'protein':{'id':'D','sequence':'76..88'}},
               {'file':{'path':str(work/'target-full.pdb'),'include':[{'chain':{'id':'A'}}],
                        'binding_types':[{'chain':btype}],'structure_groups':'all'}}]}
(work/'design.yaml').write_text(json.dumps(d,indent=2)+'\n')
print(json.dumps(dict(chosen=winner, anchor_audit=audit['anchor_audit'], glyco_sites=glyco_sites,
                      public_overlap={k:sorted(set(v)&set(anchor)) for k,v in public_contacts.items()}),indent=2))
