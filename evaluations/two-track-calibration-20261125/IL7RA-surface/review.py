import argparse
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from scipy.spatial.distance import cdist

from prepare import (LEAD, PARENT, PILOT, PROJECT, WORK, aa, digest, dump, exposure_metrics,
                     parser, surface, xyz)


def stable_core():
    source = PROJECT/'evaluations'/'il7ra-holdout-20261125'/'seed54'/LEAD/'model.pdb'
    archived = parser.get_structure('core', source)[0]
    target, binder = map(ca, (archived['A'], archived['D']))
    assert len(target) == 219
    indices = np.flatnonzero((cdist(target, binder) < 8).any(axis=1))
    mask = sorted({j for i in indices for j in range(max(0, i - 7), min(len(target), i + 8))})
    assert len(mask) >= 50
    return np.array(mask), source


def ca(chain):
    return np.array([res['CA'].coord for res in chain])


def compare(ref, new, mask):
    ref_t, ref_b = ca(ref['A']), ca(ref['D'])
    new_t, new_b = ca(new['A']), ca(new['D'])
    assert ref_b.shape == new_b.shape
    p, q = new_t[mask], ref_t[mask]
    center_p, center_q = p.mean(0), q.mean(0)
    u, _, v = np.linalg.svd((p-center_p).T @ (q-center_q))
    sign = np.diag([1, 1, np.linalg.det(u@v)])
    rot = u@sign@v
    shift = center_q - center_p@rot
    rms = lambda x, y: float(np.sqrt(np.mean(np.sum((x-y)**2, axis=1))))
    old = set(zip(*np.nonzero(cdist(ref_t, ref_b) < 8)))
    observed = set(zip(*np.nonzero(cdist(new_t, new_b) < 8)))
    return dict(target_core_RMSD_A=rms(p@rot+shift,q), binder_RMSD_A=rms(new_b@rot+shift,ref_b),
                contact_Jaccard=len(old & observed)/max(1,len(old | observed)),
                old_contacts=len(old), new_contacts=len(observed), consensus_contacts=len(old & observed))


def score(pae):
    valid = pae < 10.0
    support = valid.sum(1)
    lengths = np.maximum(support, 19)
    d0 = np.maximum(1.0, 1.24 * np.cbrt(lengths - 15) - 1.8)
    row = np.where(valid, 1.0/(1.0+(pae/d0[:,None])**2), 0.0).sum(1) / np.maximum(support,1)
    return float(row.max()), int(valid.sum())


def read_result(directory, expected, cid):
    obj = json.loads((directory/'result.json').read_text())
    path = directory/'model.pdb'
    model, binder, exposed, rel, centers = surface(path)
    if cid in expected:
        assert aa(binder) == expected[cid], cid
    target = model['A']
    assert len(target) == 219 and obj['samples'] == 1 and not obj['templates']
    assert obj['binder_msa'] == 'query only'
    assert obj['msa_sha256'] == digest(PILOT/'inputs'/'target.a3m')
    n = len(target)
    with np.load(directory/'confidence-native.npz') as conf:
        pae = conf['pae_angstrom']
    assert pae.shape == (n+len(binder), n+len(binder)) and np.isfinite(pae).all()
    a_ad, count_ad = score(pae[:n,n:])
    a_da, count_da = score(pae[n:,:n])
    prior = {}
    for line in (directory/'model_10_10.txt').read_text().splitlines():
        fields = line.split()
        if len(fields)>6 and fields[4]=='asym':
            prior[tuple(fields[:2])] = float(fields[5])
    assert abs(a_ad-prior['A','D']) < 1e-6 and abs(a_da-prior['D','A']) < 1e-6, directory
    hydrophobic = exposure_metrics(aa(binder), exposed, rel, centers)
    clashes = int((cdist(xyz(target.get_atoms()), xyz(binder.get_atoms())) < 1.5).sum())
    c_term = float(cdist([list(target)[-1]['C'].coord], xyz(binder.get_atoms())).min())
    stats = dict(seed=obj['seed'], A_to_D=a_ad,D_to_A=a_da,ipsae_min=min(a_ad,a_da),
                 A_to_D_PAE_below_10_pairs=count_ad,D_to_A_PAE_below_10_pairs=count_da,
                 hard_clashes=clashes, target_C_terminal_distance_proxy_A=c_term,path=str(path),
                 model_sha256=digest(path), **hydrophobic)
    keys=('seed','samples','loops','sampling_steps','msa_sha256','target_msa_rows','binder_msa',
          'templates','precision','gpu','checkpoint','checkpoint_sha256','schedule','masking')
    return model, stats, tuple((k,obj.get(k)) for k in keys)


def graft(path, seed, output):
    # Reuse the archived, explicit 3DI3 donor geometry with only run-specific input/output changed.
    reference = PROJECT/'evaluations'/'il7ra-holdout-20261125'/'risk'/LEAD/'graft54.py'
    text = reference.read_text()
    text,count = re.subn(r"(?m)^out=r/'ESM54-N182';out.mkdir\(exist_ok=True\)$",
                         "out=r/'glycan';out.mkdir(exist_ok=True)",text)
    assert count == 1
    text,count = re.subn(r'(?m)^for seed in \[54\]:\n f=Path\(.+\)$',
                        lambda _: f'for seed in [{seed}]:\n f=Path({str(path)!r})', text)
    assert count == 1
    text,count = re.subn(r'(?m)^ assert len\(t\)==219 and len\(b\) in \(91,93\)$',
                        ' assert len(t)==219 and 40<=len(b)<=100',text)
    assert count == 1
    output.mkdir(parents=True,exist_ok=True)
    script = output/'graft.py'
    script.write_text(text)
    with (output/'graft.log').open('w') as log:
        subprocess.run([sys.executable,str(script)],cwd=output,check=True,timeout=300,
                       stdout=log,stderr=subprocess.STDOUT)
    row = json.loads((output/'glycan'/'summary.json').read_text())[0]
    assert row['seed'] == seed
    row['template_script_sha256'] = digest(reference)
    return row


def main():
    cli = argparse.ArgumentParser(description='Review locally predicted IL7 surface variants and paired controls.')
    cli.add_argument('--candidate', required=True)
    cli.add_argument('--seed-dir', type=Path, action='append', required=True)
    cli.add_argument('--holdout', type=int, action='append', default=[])
    cli.add_argument('--output', type=Path, required=True)
    cli.add_argument('--glycan', action='store_true')
    args = cli.parse_args()
    key = args.candidate
    expected = json.loads((WORK/'panel.json').read_text())
    assert key in expected
    mask, source = stable_core()
    template = parser.get_structure('template',PILOT/'seed60'/PARENT/'model.pdb')[0]
    rows = {}
    models = {}
    for folder in args.seed_dir:
        folder = folder.resolve()
        model, stats, config = read_result(folder/key,expected,key)
        mp, parent, parent_config = read_result(folder/PARENT,expected,PARENT)
        _, lead, lead_config = read_result(folder/LEAD,expected,LEAD)
        seed = stats['seed']
        assert seed not in rows and config == parent_config == lead_config
        models[seed] = model
        stats.update(paired_parent={"id":PARENT,"ipSAE_min":parent['ipsae_min']},
                     paired_lead={"id":LEAD,"ipSAE_min":lead['ipsae_min']},
                     paired_delta_vs_parent=stats['ipsae_min']-parent['ipsae_min'],
                     paired_delta_vs_lead=stats['ipsae_min']-lead['ipsae_min'],
                     observed_hydrophobic_SASA_delta_pp=stats['hydrophobic_SASA_pct']-parent['hydrophobic_SASA_pct'],
                     observed_largest_patch_delta_A2=stats['largest_patch_A2']-parent['largest_patch_A2'],
                     pose_vs_template=compare(template,model,mask), pose_vs_paired_parent=compare(mp,model,mask),
                     protocol=dict(config))
        if args.glycan:
            stats['N182_geometry_only'] = graft(Path(stats['path']),seed,args.output.resolve().parent/f'N182-seed{seed}')
        rows[seed] = stats
    if args.holdout:
        assert len(set(args.holdout)) == len(args.holdout) and set(args.holdout) <= rows.keys()
    stability = []
    for i, (seed, model) in enumerate(models.items()):
        for other, alt in list(models.items())[i+1:]:
            stability.append(dict(seed=seed, comparison=other, **compare(model,alt,mask)))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    dump(args.output,dict(candidate=key, target_core_source=str(source),target_core_sha256=digest(source),
                          target_core_1_based_positions=(mask+1).tolist(),seeds=rows,
                          declared_holdouts=args.holdout,cross_seed_pose=stability,
                          N182_construct='geometry proxy; experimental construct and glycan occupancy separate',
                          C_terminal_tag='distance proxy; actual tag construct requires separate confirmation'))
    print(json.dumps(dict(candidate=key,seeds=sorted(rows),output=str(args.output),glycan_checked=args.glycan)))


if __name__ == '__main__':
    main()
