import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

root = Path(__file__).resolve().parent
evaluations = root.parent
project = evaluations.parent
previous = evaluations / 'two-track-calibration-20261125'
bridge = previous / 'bridge'
calibration = project / 'runs/TL1A/esmfold2-calibration-20261120'
weights = calibration / 'weights-xet'
plan = json.loads((root / 'preregister.json').read_text())
profiles = json.loads((bridge / 'profiles.json').read_text())
sys.path.insert(0, str(bridge))
import review as scorer
sys.path.insert(0, str(previous / 'independent'))
import screen as geometry
from evidence.strict_score import score_pae
scorer.context['E'] = evaluations
mmcif = MMCIFParser(QUIET=True)
pdb = PDBParser(QUIET=True)

def read(path):
    return json.loads(path.read_text())

def dump(path, value):
    tmp = path.with_suffix('.pending')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def load_model(path):
    return (mmcif if path.suffix.lower() == '.cif' else pdb).get_structure('complex', path)[0]

def seq(chain):
    return ''.join(seq1(x.resname) for x in chain if 'CA' in x)

def publish_inputs(track, work, sequences):
    d = work / 'inference'
    (d / 'inputs').mkdir(parents=True, exist_ok=True)
    for filename in ('target.fasta', 'target.a3m', 'ipsae-pinned.py'):
        path = d / 'inputs' / filename
        if not path.exists():
            path.symlink_to((bridge / track / 'inputs' / filename).resolve())
    dump(work / 'profiles.json', profiles)
    old = evaluations / 'two-track-motif-epitope-20261125' / 'history' / track / 'inference/predict.py'
    (d / 'predict.py').write_bytes(old.read_bytes())
    dump(d / 'inputs/sequences.json', sequences)

def run(seed, ids, track, work, profile=None):
    profile = profile or plan['primary_profile'][track]
    status_path = work / f'status-{seed}.json'
    dest = work / 'inference'
    seqs = read(dest / 'inputs/sequences.json')
    ready = []
    pending = []
    for cid in ids:
        target_dir = dest / f'seed{seed}' / cid
        if (target_dir/'result.json').exists():
            observation(target_dir, track, cid, seed, profile, seqs[cid])
            ready.append(cid)
        else:
            pending.append(cid)
    if pending:
        args = [sys.executable, '-u', str(dest/'predict.py'), str(weights), *pending]
        env = dict(os.environ, PYTHONPATH=str(calibration/'biohub-esm'), HF_HUB_OFFLINE='1',
                   OMP_NUM_THREADS='4', CUDA_VISIBLE_DEVICES='0', ESM_SEED=str(seed),
                   ESM_BRIDGE_PROFILE=profile, ESM_STATUS_FILE=status_path.name)
        started = time.monotonic()
        with (work/f'inference-{seed}.log').open('a') as log:
            subprocess.run(args, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        with (work/'gpu-events.jsonl').open('a') as log:
            log.write(json.dumps(dict(seed=seed,profile=profile,new_ids=pending,reused_ids=ready,
                                      wall_seconds=round(time.monotonic()-started,2)))+'\n')
    return {cid:observation(dest/f'seed{seed}'/cid,track,cid,seed,profile,seqs[cid]) for cid in ids}

def observation(d, track, cid, seed, profile, sequence):
    o = read(d/'result.json')
    expected = profiles['profiles'][profile]
    assert (o['id'],o['seed'],o['samples'],o['protocol'])==(cid,seed,1,profile),d
    assert (o['loops'],o['sampling_steps'],o['executed_sampling_steps'])==(
        expected['loops'],expected['schedule_entries'],expected['executed_steps']),d
    assert o['gpu']==profiles['device'] and not o['templates'] and o['binder_msa']=='query only',d
    assert o['msa_sha256']==sha(bridge/track/'inputs/target.a3m'),d
    model = pdb.get_structure('obs',d/'model.pdb')[0]
    trace = d/'schedule-trace.json'
    assert (d/'model.cif').is_file() and trace.is_file() and read(trace)['executed_steps']==expected['executed_steps']
    assert seq(model['D'])==sequence,d
    assert all(seq(model[c])==target_seqs[track] for c in ('ABC' if track=='TL1A' else 'A')),d
    coords = {c.id:geometry.ca(c) for c in model}
    raw = np.load(d/'confidence-native.npz')
    pae = raw['pae_angstrom']
    assert pae.shape==(sum(len(x) for x in coords.values()),)*2 and np.isfinite(pae).all(),d
    s = score_pae(pae, track, [(chain, len(x)) for chain,x in coords.items()])
    report = interface_contacts(coords, pae, track)
    _, hydro, clashes = scorer.context['read'](d/'model.pdb')
    record = dict(id=cid,seed=seed,profile=profile,scores=s,contact_PAE=report,hydrophobic_SASA_pct=hydro,
                  hard_overlaps=clashes,source=str(d.relative_to(evaluations)),
                  raw_confidence_sha256=sha(d/'confidence-native.npz'),model_sha256=sha(d/'model.pdb'))
    return record, coords

def interface_contacts(coords, pae, track):
    length = len(target_seqs[track])
    names = ('ABC' if track=='TL1A' else 'A')
    offset=length*len(names)
    output = {}
    for number,chain in enumerate(names):
        sl = slice(number*length,(number+1)*length)
        actual = cdist(coords[chain],coords['D'])<8.
        directions=(pae[sl,offset:],pae[offset:,sl].T)
        for label, matrix in zip((f'{chain}_to_D',f'D_to_{chain}'),directions):
            contact=matrix[actual]
            output[label]=dict(contact_pairs=int(actual.sum()),below10_on_contacts=int((contact<10.).sum()),
                    below10_all_pairs=int((matrix<10.).sum()),all_pairs=matrix.size,
                    contact_PAE_median_A=float(np.median(contact)) if contact.size else None,
                    contact_PAE_P90_A=float(np.quantile(contact,.90)) if contact.size else None)
    return output

def design_coordinates(row, track):
    model = load_model(Path(row['source']))
    binder = model[row.get('binder_chain','D')]
    targets = [k for k in model if k.id!=binder.id and len(k)>=100]
    assert len(targets)==(3 if track=='TL1A' else 1), row['id']
    labels = row.get('target_output_to_canonical') or dict(zip((c.id for c in targets),'ABC'))
    observed = {}
    for chain in targets:
        target = target_seqs[track]
        index = geometry.residue_map(target,chain)
        mapped = np.full((len(target),3),np.nan)
        coords = geometry.ca(chain)
        for i,j in index.items():mapped[i]=coords[j]
        observed[labels[chain.id]]=mapped
    observed['D'] = geometry.ca(binder)
    return observed

def design_pose(reference, predicted, track, fixed_mask=None):
    from itertools import permutations
    chains = tuple(sorted(set(reference)-{'D'}))
    all_maps = []
    mask = np.asarray(fixed_mask) if fixed_mask is not None else (np.arange(16,180) if track=='TL1A' else il7_mask)
    for labels in permutations(chains):
        ref_core=[]
        pred_core=[]
        ref_contacts=set()
        pred_contacts=set()
        for c,r in zip(chains,labels):
            a=reference[r]
            b=predicted[c]
            paired=mask[np.isfinite(a[mask]).all(1)]
            assert len(paired)>30
            ref_core.append(a[paired])
            pred_core.append(b[paired])
            observed=np.flatnonzero(np.isfinite(a).all(1))
            ref_contacts.update((r,int(observed[i]),int(j)) for i,j in zip(*np.where(cdist(a[observed],reference['D'])<8)))
            pred_contacts.update((r,int(observed[i]),int(j)) for i,j in zip(*np.where(cdist(b[observed],predicted['D'])<8)))
        rot,t,core_rmsd=geometry.fit(np.concatenate(pred_core),np.concatenate(ref_core))
        binder_rmsd=float(np.sqrt((((predicted['D']@rot+t-reference['D'])**2).sum(1)).mean()))
        jaccard=len(ref_contacts&pred_contacts)/max(1,len(ref_contacts|pred_contacts))
        all_maps.append(dict(chain_map=''.join(labels),target_rmsd_A=core_rmsd,binder_rmsd_A=binder_rmsd,jaccard=jaccard))
    plausible=[a for a in all_maps if a['target_rmsd_A']<=3]
    best=min(plausible,key=lambda q:(-q['jaccard'],q['binder_rmsd_A'])) if plausible else min(
         all_maps,key=lambda q:q['target_rmsd_A'])
    return dict(**best,all_maps=all_maps,passed=bool(plausible and best['binder_rmsd_A']<=plan['pose_RMSD_A']
                                                  and best['jaccard']>=plan['contact_Jaccard']))

def score_deltas(candidate,parent):
    return {key:candidate['scores'][key]-parent['scores'][key]
            for key in ('best_pair_min','worst_pair_min','merged_min')}

target_seqs={t:''.join((bridge/t/'inputs/target.fasta').read_text().splitlines()[1:]) for t in ('TL1A','IL7RA')}
il7_mask=np.array(read(previous/'diagnostics/interface-archive-review.json')['IL7RA']['epitope_core_indices1'])-1
