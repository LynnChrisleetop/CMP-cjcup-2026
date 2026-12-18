from pathlib import Path
from collections import Counter
import csv
import hashlib
import json
import sys
import numpy as np
from Bio.PDB import PDBParser, MMCIFIO, MMCIFParser
from scipy.spatial.distance import cdist

work = Path(__file__).resolve().parent
project = work.parents[3]
archive_module = project / 'evaluations/two-track-calibration-20261125/independent'
archive = archive_module / 'IL7RA'
sys.path.insert(0, str(archive_module))
from screen import residue_map, ca, seq

def write(name, value):
    path = work / name
    data = json.dumps(value, indent=2, ensure_ascii=False) + '\n'
    if path.is_file() and path.read_text() == data:
        return
    path.write_text(data)

def sha(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()

def summary(block, pairs):
    values = [float(block[i,j]) for i,j in sorted(pairs)]
    return {'count': len(values), 'under10': sum(x < 10 for x in values),
            'median_A': float(np.median(values)) if values else None,
            'p90_A': float(np.quantile(values,.9)) if values else None}

pdb = PDBParser(QUIET=True)
cif = MMCIFParser(QUIET=True)
archive_rows = json.loads((archive / 'nominees.json').read_text())
archive_metrics = json.loads((archive / 'complex-observations.json').read_text())
archive_overview = json.loads((project/'evaluations/two-track-motif-epitope-20261125/IL7RA/property-review/archived-low-directional-pae.json').read_text())
records = []
control_specs = ['il7_long_design_7_1']
for archived in archive_rows:
    candidate = archived['id']
    if candidate not in ('il7ra_c25_boltz_design_2_1','il7ra_c25_boltz_design_3_1'):
        continue
    folder = archive / 'seed61' / candidate
    predicted = pdb.get_structure(candidate, folder/'model.pdb')[0]
    source = Path(archived['source'])
    original = cif.get_structure(candidate, source)[0]
    binder = original[archived['binder_chain']]
    receptor, = [chain for chain in original if chain is not binder]
    assert seq(binder) == seq(predicted['D'])
    mapping = residue_map(seq(predicted['A']), receptor)
    reverse = {v:k for k,v in mapping.items()}
    designed_d = cdist(ca(receptor),ca(binder))
    predicted_d = cdist(ca(predicted['A']),ca(predicted['D']))
    designed = {(reverse[i],j) for i,j in zip(*np.where(designed_d<8))}
    inferred = {(i,j) for i,j in zip(*np.where(predicted_d<8)) if i in mapping}
    pae = np.load(folder/'confidence-native.npz')['pae_angstrom']
    assert pae.shape == (219+len(binder),)*2
    ad, da = pae[:219,219:], pae[219:,:219].T
    bins = {'retained': designed & inferred, 'lost': designed - inferred, 'gained': inferred - designed}
    per_bin = {}
    for label, pairs in bins.items():
        per_bin[label] = {'A_to_D': summary(ad,pairs), 'D_to_A': summary(da,pairs),
                         'pairs': [{'target_uniprot': int(i)+21, 'binder_position': int(j)+1,
                                    'target_AA': seq(predicted['A'])[i], 'binder_AA': seq(binder)[j],
                                    'design_Ca_A': float(designed_d[mapping[i],j]),
                                    'refold_Ca_A': float(predicted_d[i,j]), 'A_to_D_PAE_A': float(ad[i,j]),
                                    'D_to_A_PAE_A': float(da[i,j])} for i,j in sorted(pairs)]}
    records.append({'id':candidate,'source_structure':str(source),'source_sha256':sha(source),
                    'model_sha256':sha(folder/'model.pdb'),'pae_sha256':sha(folder/'confidence-native.npz'),
                    'contact_pair_Jaccard':len(bins['retained'])/len(designed|inferred),
                    'whole_below10':{'A_to_D':int((ad<10).sum()),'D_to_A':int((da<10).sum()),
                                     'all_pairs_per_direction':ad.size},'contact_partitions':per_bin})
control_folder = archive/'seed61'/control_specs[0]
control = archive_overview['control']
control['model_sha256'] = sha(control_folder/'model.pdb')
control['pae_sha256'] = sha(control_folder/'confidence-native.npz')
write('archive-contact-diagnostics.json', {'seed':61,'common_target_numbering':'UniProt P16871-1, Glu21–Asp239',
      'contact_cutoff_A':8,'PAE_cutoff_A':10,'candidates':records,'archived_7_1':control,
      'archived_paired_metrics_source':str(archive/'complex-observations.json')})
parent_id = 'il7ra_c25_boltz_design_3_1'
parent_row = next(row for row in archive_rows if row['id'] == parent_id)
structure = cif.get_structure(parent_id,parent_row['source'])
model = structure[0]
binder = model[parent_row['binder_chain']]
parent = seq(binder)
ledger = {row['candidate_id']: row['sequence'] for row in csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t')}
assert ledger[parent_id] == parent
assert len(parent) == 80 and parent[79] == 'E'
variation = parent[:79] + 'Q'
assert variation[:79] == parent[:79] and variation[-1] != parent[-1]
assert variation not in set(ledger.values()), 'already registered'
spot = list(binder)[79]
assert spot.resname == 'GLU'
for atom in list(spot):
    if atom.name not in {'N','CA','C','O','OXT','CB','CG','CD','OE1'}:
        spot.detach_child(atom.id)
spot.resname = 'GLN'
out = work/'c25-E80Q-backbone.cif'
io = MMCIFIO()
io.set_structure(structure)
io.save(str(out))
assert seq(cif.get_structure('check',out)[0][binder.id]) == variation
row = {'id':'il7ra_c25_3_1_e80q','sequence':variation,'parent':parent_id,'source':str(out),
       'binder_chain':binder.id,'target_output_to_canonical':{'B':'A'},
       'backbone':'il7ra_c25_boltz_design_3','generator':'single conservative substitution'}
write('panel.json',[row])
write('extra-controls.json',control_specs)
prereg = json.loads((work.parents[1]/'preregister.json').read_text())
write('single-factor-preregister.json', {'seed_block':{'screen':prereg['screen_seed'],'holdout':prereg['holdout_seeds']},
    'primary_profile':prereg['primary_profile']['IL7RA'],'factor':'E80Q neutralizes the terminal side-chain carboxylate at the same side-chain length',
    'unchanged':'all other residues, free terminal carboxylate, full target, standard target MSA, no template, query-only binder and one sample',
    'parent':parent_id,'positive_control':control_specs[0],'archived_parent_selection':'3_1 modestly higher score and separated weak secondary contact cluster',
    'hypothesis':'Neutralizing the side chain may improve positional support at the archived weak receptor 211–213 / binder 79–80 edge. A single test cannot determine a general charge mechanism.',
    'contrast':'E80Q against paired 3_1 on each preselected seed. 7_1 calibrates run integrity only.',
    'primary_endpoints':['directional ipSAE and ipSAE_min','fixed archived receptor 211–213/binder 79–80 PAE and contact status','own design pose and seed-repeat RMSD/Jaccard'],
    'supports_mechanism':'lower weaker-direction median PAE and coordinate recovery in the locked edge subset with stable overall pose; compare overall interface PAE separately',
    'holdout_gate':{'delta_ipSAE_min_min':0.02,'pose_RMSD_max_A':3,'contact_pair_Jaccard_min':0.60,
                    'raw_hard_overlap_min_A':1.5,'pass_each_of_two_blind_holdouts':True},
    'precheck_hashes':{x:sha(work/x) for x in ('archive-contact-diagnostics.json','c25-E80Q-backbone.cif','panel.json','extra-controls.json')},
    'final_property_checks':['N182 and nearby glycosite over conformers','C-terminal His tag geometry','local novelty check'],
    'pipeline_profiles_are_internal':True})
files = ['prepare.py','archive-contact-diagnostics.json','c25-E80Q-backbone.cif','panel.json','extra-controls.json','single-factor-preregister.json']
(work/'INPUT-SHA256SUMS').write_text(''.join(f'{sha(work/x)}  {x}\n' for x in files))
print(json.dumps({'id':row['id'],'parent':parent_id,'reference':str(out),'screen_seed':prereg['screen_seed'],'holdouts':prereg['holdout_seeds'],'panel':str(work/'panel.json')}))

