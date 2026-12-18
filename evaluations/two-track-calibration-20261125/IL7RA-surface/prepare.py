from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import csv
import json
import os
import re
import shutil
import subprocess

import numpy as np
import torch
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.DSSP import residue_max_acc
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist


WORK = Path(__file__).resolve().parent
PROJECT = WORK.parents[2]
PILOT = PROJECT / 'evaluations' / 'il7ra-independent-pilot-20261125'
TOOLS = PROJECT.parents[2] / 'opt' / 'cjcup-toolkit-v14'
MPNN = TOOLS / 'ProteinMPNN'
PYTHON = TOOLS / 'modern-reuse-env' / 'bin' / 'python'
WEIGHTS = MPNN / 'soluble_model_weights' / 'v_48_020.pt'
PARENT = 'il7_boltz_independent_design_3_0'
LEAD = 'il7_long_design_7_1'
ARCHIVE_SEEDS = (46, 60)
DESIGN_SEEDS = {46: 7301, 60: 7302}
HYDROPHOBIC = frozenset('AVILMFWYC')
SEQUON = re.compile(r'(?=(N[^P][ST]))')
MAX_SURFACE_SITES = 6
TARGET_DISTANCE = 8.0
SASA_A2 = 35.0
RSA = 0.35
PATCH_NEIGHBOR_A = 8.0
SASA_POINTS = 100
PANEL_SIZE = 4
parser = PDBParser(QUIET=True)


def dump(path, value):
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def aa(chain):
    return ''.join(seq1(residue.resname) for residue in chain)


def xyz(atoms):
    return np.asarray([atom.coord for atom in atoms if atom.element not in {'H', 'D'}])


def surface(path, chain_id='D'):
    model = parser.get_structure(path.stem, path)[0]
    chain = model[chain_id].copy()
    for residue in chain:
        for atom in list(residue):
            if atom.element in {'H', 'D'}:
                residue.detach_child(atom.id)
    ShrakeRupley(n_points=SASA_POINTS).compute(chain, level='R')
    exposed = {i: float(res.sasa) for i, res in enumerate(chain, 1)}
    rel = {i: exposed[i] / residue_max_acc['Sander'][res.resname]
           for i, res in enumerate(chain, 1)}
    center = np.asarray([(res['CB'] if 'CB' in res else res['CA']).coord for res in chain])
    return model, chain, exposed, rel, center


def exposure_metrics(sequence, exposed, rel, center):
    # For proposed sequences the caller supplies parental geometry; those values are proxies.
    hydro = {i for i, aa_one in enumerate(sequence, 1) if aa_one in HYDROPHOBIC}
    surface_hydro = {i for i in hydro if exposed[i] >= SASA_A2 and rel[i] >= RSA}
    remaining = set(surface_hydro)
    patches = []
    while remaining:
        group = {remaining.pop()}
        frontier = list(group)
        while frontier:
            v = frontier.pop()
            neighbors = {u for u in remaining
                         if np.linalg.norm(center[u - 1] - center[v - 1]) <= PATCH_NEIGHBOR_A}
            remaining.difference_update(neighbors)
            group.update(neighbors)
            frontier.extend(sorted(neighbors))
        patches.append(dict(sites=sorted(group), area_A2=sum(exposed[i] for i in group)))
    patches.sort(key=lambda patch: (-patch['area_A2'], patch['sites']))
    return dict(hydrophobic_SASA_pct=100 * sum(exposed[i] for i in hydro) / sum(exposed.values()),
                largest_patch_A2=patches[0]['area_A2'] if patches else 0.0,
                patches=patches)


def archive():
    snapshots = {}
    for seed in ARCHIVE_SEEDS:
        folder = PILOT / f'seed{seed}' / PARENT
        path = folder / 'model.pdb'
        model, binder, exposed, relative, centers = surface(path)
        target = xyz(model['A'].get_atoms())
        min_target = {i: float(cdist(xyz(r), target).min()) for i, r in enumerate(binder, 1)}
        result = json.loads((folder / 'result.json').read_text())
        assert result['seed'] == seed and result['samples'] == 1 and not result['templates']
        assert result['binder_msa'] == 'query only' and result['msa_sha256'] == digest(PILOT / 'inputs' / 'target.a3m')
        assert [r.id for r in binder] == [(' ', i, ' ') for i in range(1, len(binder) + 1)]
        snapshots[seed] = dict(path=path, model=model, sequence=aa(binder), exposed=exposed,
                               relative=relative, centers=centers, min_target=min_target)
    seqs = {x['sequence'] for x in snapshots.values()}
    assert len(seqs) == 1
    parent = seqs.pop()
    known = json.loads((PILOT / 'inputs' / 'sequences.json').read_text())
    assert known[PARENT] == parent
    assert all(40 <= len(s) <= 100 for s in (parent, known[LEAD]))
    return parent, known[LEAD], snapshots


def prepare_sites(parent, snapshots):
    metrics = {seed: exposure_metrics(parent, x['exposed'], x['relative'], x['centers'])
               for seed, x in snapshots.items()}
    insights = {}
    for i, one in enumerate(parent, 1):
        distances = {seed: x['min_target'][i] for seed, x in snapshots.items()}
        exposures = {seed: x['exposed'][i] for seed, x in snapshots.items()}
        relatives = {seed: x['relative'][i] for seed, x in snapshots.items()}
        if one not in HYDROPHOBIC:
            decision = 'parent_not_hydrophobic'
        elif min(distances.values()) < TARGET_DISTANCE:
            decision = 'protected_near_interface'
        elif min(exposures.values()) < SASA_A2 or min(relatives.values()) < RSA:
            decision = 'protected_below_exposure_threshold'
        else:
            decision = 'eligible'
        hits = sum(bool(m['patches'] and i in m['patches'][0]['sites']) for m in metrics.values())
        insights[i] = dict(distance_to_target_A=distances, absolute_SASA_A2=exposures,
                           relative_SASA=relatives, largest_patch_membership_count=hits, decision=decision)
    eligible = sorted((i for i, x in insights.items() if x['decision'] == 'eligible'),
                      key=lambda i: (-insights[i]['largest_patch_membership_count'],
                                     -min(insights[i]['absolute_SASA_A2'].values()), i))
    sites = sorted(eligible[:MAX_SURFACE_SITES])
    if not sites:
        raise RuntimeError('No exposed hydrophobic sites pass shared protection rules')
    for i in eligible[MAX_SURFACE_SITES:]:
        insights[i]['decision'] = 'eligible_deferred_for_small_batch'
    return sites, metrics, insights


def generate(snapshots, sites, length):
    generated = defaultdict(list)
    for seed, snap in snapshots.items():
        folder = WORK / f'design-backbone-{seed}'
        folder.mkdir(exist_ok=True)
        pdb = folder / f'parent_seed{seed}.pdb'
        io = PDBIO()
        io.set_structure(snap['model'])
        io.save(str(pdb))
        fixed = folder / 'fixed.jsonl'
        fixed.write_text(json.dumps({pdb.stem: {'A': [], 'D': [i for i in range(1, length + 1)
                                                               if i not in sites]}}) + '\n')
        result_path = folder / 'out' / 'seqs' / f'{pdb.stem}.fa'
        args = [str(PYTHON), '-u', str(MPNN / 'protein_mpnn_run.py'), '--pdb_path', str(pdb),
                '--pdb_path_chains', 'D', '--fixed_positions_jsonl', str(fixed),
                '--out_folder', str(folder / 'out'), '--num_seq_per_target', '8',
                '--sampling_temp', '0.1 0.2', '--batch_size', '4',
                '--use_soluble_model', '--model_name', 'v_48_020', '--omit_AAs', 'C',
                '--seed', str(DESIGN_SEEDS[seed])]
        config = folder / 'command.json'
        command = dict(argv=args, gpu_visible=False, weights_sha256=digest(WEIGHTS),
                       input_sha256=digest(pdb), fixed_sha256=digest(fixed),
                       proteinmpnn_commit=subprocess.check_output(['git', '-C', MPNN, 'rev-parse', 'HEAD'],
                                                                  text=True).strip())
        if config.is_file() and json.loads(config.read_text()) != command:
            raise RuntimeError(f'{folder}: existing generation configuration differs')
        dump(config, command)
        done = folder / 'complete.json'
        if done.is_file():
            assert json.loads(done.read_text())['fasta_sha256'] == digest(result_path)
        else:
            env = dict(os.environ, CUDA_VISIBLE_DEVICES='', OMP_NUM_THREADS='2', MKL_NUM_THREADS='2',
                       HF_HUB_OFFLINE='1', PYTHONDONTWRITEBYTECODE='1')
            with (folder / 'mpnn.log').open('w') as log:
                subprocess.run(args, cwd=folder, stdout=log, stderr=subprocess.STDOUT, env=env, check=True,
                               timeout=180)
            log = (folder / 'mpnn.log').read_text()
            assert 'Using ProteinMPNN trained on soluble proteins only!' in log
            assert 'fixed_positions_jsonl is NOT loaded' not in log
            result_lines = result_path.read_text().splitlines()
            assert len(result_lines) == 34 and result_lines[1].split('/')[-1] == snap['sequence']
            dump(done, {'fasta_sha256': digest(result_path)})
        lines = result_path.read_text().splitlines()
        for header, seq in zip(lines[2::2], lines[3::2]):
            values = dict(re.findall(r'(T|sample|(?<!global_)score)=([0-9.]+)', header))
            assert all(x in values for x in ('score', 'T', 'sample')), header
            generated[seq.split('/')[-1]].append(dict(archive_seed=seed, design_seed=DESIGN_SEEDS[seed],
                                                       temperature=float(values['T']), sample=int(values['sample']),
                                                       mpnn_score=float(values['score'])))
    return generated


def select(parent, snapshots, sites, baseline, generated):
    known = set()
    with (PROJECT / 'registry' / 'candidates.tsv').open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            known.add(row['sequence_sha256'])
    rows = []
    for seq, source in generated.items():
        assert len(seq) == len(parent) and set(seq) <= set('ACDEFGHIKLMNPQRSTVWY')
        changes = [i for i, (orig, prop) in enumerate(zip(parent, seq), 1) if orig != prop]
        assert set(changes) <= set(sites), 'SolubleMPNN edited a fixed position'
        hash_value = sha256(seq.encode()).hexdigest()
        if not changes:
            gate = 'unchanged_parent'
        elif hash_value in known:
            gate = 'already_registered'
        elif 'C' in seq and seq.count('C') > parent.count('C'):
            gate = 'new_cysteine'
        elif {(m.start(), m.group(1)) for m in SEQUON.finditer(seq)} - {
                (m.start(), m.group(1)) for m in SEQUON.finditer(parent)}:
            gate = 'new_n_linked_sequon'
        else:
            gate = 'eligible'
        est = {}
        for seed, snap in snapshots.items():
            m = exposure_metrics(seq, snap['exposed'], snap['relative'], snap['centers'])
            est[seed] = {
                'hydrophobic_SASA_delta_pp_proxy': m['hydrophobic_SASA_pct'] - baseline[seed]['hydrophobic_SASA_pct'],
                'largest_patch_delta_A2_proxy': m['largest_patch_A2'] - baseline[seed]['largest_patch_A2'],
            }
        if gate == 'eligible' and any(m['hydrophobic_SASA_delta_pp_proxy'] >= 0 for m in est.values()):
            gate = 'no_hydrophobic_improvement_proxy'
        row_id = 'il7_independent_surface_' + hash_value[:10]
        rows.append(dict(id=row_id, sequence=seq, sequence_sha256=hash_value, mutation_count=len(changes),
                         edits=[f'{parent[i - 1]}{i}{seq[i - 1]}' for i in changes],
                         changed_sites=changes, gate=gate, template_surface_proxy=est,
                         best_mpnn_score=min(x['mpnn_score'] for x in source), generation_provenance=source))
    def rank(row):
        metrics = row['template_surface_proxy'].values()
        return (max(m['largest_patch_delta_A2_proxy'] for m in metrics),
                max(m['hydrophobic_SASA_delta_pp_proxy'] for m in metrics),
                row['mutation_count'], row['best_mpnn_score'], row['sequence_sha256'])
    eligible = sorted((r for r in rows if r['gate'] == 'eligible'), key=rank)
    picks = []
    designs = set()
    # Reserve one low-edit control where MPNN samples one, then favor different residue sets.
    singles = [r for r in eligible if r['mutation_count'] == 1]
    if singles:
        picks.append(singles[0])
        designs.add(tuple(singles[0]['changed_sites']))
    for row in eligible:
        if len(picks) >= PANEL_SIZE:
            break
        changed = tuple(row['changed_sites'])
        if changed in designs:
            continue
        picks.append(row)
        designs.add(changed)
    return rows, picks


def main():
    parent, lead, snapshots = archive()
    sites, baseline, insights = prepare_sites(parent, snapshots)
    dump(WORK / 'protection.json',
         dict(parent=PARENT, templates={seed: {'path': str(x['path']), 'sha256': digest(x['path'])}
                                        for seed, x in snapshots.items()},
              transferable_policy=dict(min_heavy_atom_target_distance_A=TARGET_DISTANCE,
                                       min_absolute_SASA_A2=SASA_A2, min_relative_SASA=RSA,
                                       sasa_n_points=SASA_POINTS, patch_neighbor_CB_or_CA_A=PATCH_NEIGHBOR_A),
              mutable_sites=sites, per_site=insights, baseline_surface_metrics=baseline))
    generated = generate(snapshots, sites, len(parent))
    rows, picks = select(parent, snapshots, sites, baseline, generated)
    dump(WORK / 'generated.json', rows)
    selected = [dict(id=x['id'], sequence=x['sequence'], sequence_sha256=x['sequence_sha256'],
                     source=str(snapshots[60]['path']), binder_chain='D', edits=x['edits'])
                for x in picks]
    dump(WORK / 'selected.json', selected)
    dump(WORK / 'panel.json', {PARENT: parent, LEAD: lead, **{x['id']: x['sequence'] for x in picks}})
    fold_only = WORK / 'fold-only.py'
    shutil.copy2(PILOT / 'fold-only.py', fold_only)
    summary = dict(stage='cpu_proposal_complete', generated_records=sum(map(len, generated.values())),
                   unique_sequences=len(rows), eligible=sum(x['gate']=='eligible' for x in rows),
                   mutable_sites=sites, monomer_panel=[x['id'] for x in selected],
                   full_complex_existing_controls=[PARENT, LEAD],
                   proteinmpnn_cpu_only=True, full_complex_jobs_started=False,
                   torch_version=torch.__version__, input_msa_sha256=digest(PILOT/'inputs'/'target.a3m'),
                   note='Template-geometry estimates are selection proxies, awaiting fold and paired refolds')
    dump(WORK / 'summary.json', summary)
    manifest_files = [WORK / name for name in ('prepare.py', 'protection.json', 'generated.json','selected.json',
                                                'panel.json','summary.json','fold-only.py')]
    for seed in ARCHIVE_SEEDS:
        folder = WORK / f'design-backbone-{seed}'
        manifest_files.extend((folder/'command.json',folder/'fixed.jsonl',folder/'complete.json',
                               folder/'out'/'seqs'/f'parent_seed{seed}.fa'))
    (WORK / 'SHA256SUMS').write_text(''.join(f'{digest(p)}  {p.relative_to(WORK)}\n' for p in manifest_files))
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
