import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from Bio.PDB import MMCIFParser

work = Path(__file__).resolve().parent
evaluations = work.parents[1]
project = evaluations.parent
esm = work / 'ESM'
calibration = project / 'runs/TL1A/esmfold2-calibration-20261120'
weights = calibration / 'weights-xet'
settings = json.loads((work / 'protocol.json').read_text())
candidate = settings['native_candidate']
parent = settings['parent']
source = Path(json.loads((work / 'selected.json').read_text())[0]['source'])
env = dict(os.environ, PYTHONPATH=str(calibration/'biohub-esm'), OMP_NUM_THREADS='4',
           PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True')
review = evaluations / 'two-track-symmetry-review-20261125/review-waves.py'
helpers = {'__file__': str(review)}
exec(review.read_text().split('pdirs=')[0], helpers)

def run(script, log, *extra, **overrides):
    with (work/log).open('a') as stream:
        subprocess.run([sys.executable, '-u', str(esm/script), str(weights), *extra],
                       env=dict(env, **overrides), stdout=stream, stderr=subprocess.STDOUT, check=True)

def status(stage, **data):
    tmp = work/'state.tmp'
    tmp.write_text(json.dumps(dict(stage=stage, **data), indent=2)+'\n')
    tmp.replace(work/'state.json')

def score(matrix):
    pass_cutoff = matrix < 10
    count = pass_cutoff.sum(axis=1)
    d0 = np.maximum(1,1.24*np.cbrt(np.maximum(count,19)-15)-1.8)
    return float(((pass_cutoff/(1+(matrix/d0[:,None])**2)).sum(axis=1)/np.maximum(count,1)).max())

def evaluate(seed):
    status('complex_screen' if seed==settings['screen_seed'] else 'complex_holdout', seed=seed)
    run('predict.py', f'complex-{seed}.log', candidate, parent, ESM_SEED=str(seed),
        ESM_STATUS_FILE=f'status-{seed}.json')
    rows=[]
    for cid in (candidate,parent):
        dest=esm/f'seed{seed}'/cid
        pae=np.load(dest/'confidence-native.npz')['pae_angstrom']
        chains={}
        for number,chain in enumerate('ABC'):
            sl=slice(180*number,180*(number+1))
            chains[f'{chain}_to_D']=score(pae[sl,540:])
            chains[f'D_to_{chain}']=score(pae[540:,sl])
        pairs=[min(chains[f'{chain}_to_D'], chains[f'D_to_{chain}']) for chain in 'ABC']
        ca,hydro,clash=helpers['read'](dest/'model.pdb')
        rows.append(dict(candidate_id=cid,seed=seed,**chains,best_pair_min=max(pairs),worst_pair_min=min(pairs),
           merged_min=min(score(pae[:540,540:]),score(pae[540:,:540])),hard_clashes=clash,
           hydrophobic_SASA_pct=hydro,path=str(dest),coordinates=ca))
    return rows

def pose(a,b):
    maps=helpers['metrics'](a,b)
    acceptable=[x for x in maps if x['target_core_rmsd_A']<=3]
    best=min(acceptable,key=lambda x:(-x['contact_jaccard'],x['binder_pose_rmsd_A'])) if acceptable else min(
        maps,key=lambda x:x['target_core_rmsd_A'])
    passed=bool(acceptable and best['binder_pose_rmsd_A']<=settings['max_pose_RMSD_A']
                and best['contact_jaccard']>=settings['min_contact_jaccard'])
    return dict(passed=passed,**best,all_maps=maps)

def records(rows):
    keys=list(rows[0])
    keys.remove('coordinates')
    with (work/'paired-evaluations.tsv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,keys,delimiter='\t',extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)

try:
    status('single_fold')
    run('fold-only.py','fold-only.log')
    fold=json.loads((esm/'fold-only/results.json').read_text())[candidate]
    if not fold['passed']:
        status('complete', fold=fold, decision='failed_monomer_fold', full_complex=0, promoted=False)
        sys.exit(0)
    design=MMCIFParser(QUIET=True).get_structure('design',source)[0]
    designed_ca={chain.id:np.array([r['CA'].coord for r in chain]) for chain in design}
    first=evaluate(settings['screen_seed'])
    first_pose=pose(designed_ca,first[0]['coordinates'])
    records(first)
    if not first_pose['passed'] or first[0]['hard_clashes'] or first[0]['best_pair_min']+settings[
            'max_screen_score_drop_below_parent']<first[1]['best_pair_min']:
        status('complete', fold=fold, design_pose=first_pose, decision='failed_complex_screen',
               full_complex=2, promoted=False)
        sys.exit(0)
    holdout=evaluate(settings['holdout_seed'])
    records(first+holdout)
    holdout_pose=pose(designed_ca,holdout[0]['coordinates'])
    repeat=pose(first[0]['coordinates'],holdout[0]['coordinates'])
    status('complete',fold=fold, design_pose=first_pose, holdout_pose=holdout_pose, cross_seed_pose=repeat,
           decision='await_properties_review' if holdout_pose['passed'] and repeat['passed'] and
               not holdout[0]['hard_clashes'] and
               holdout[0]['best_pair_min']+settings['max_screen_score_drop_below_parent']>=holdout[1]['best_pair_min']
             else 'failed_holdout',full_complex=4,promoted=False)
except Exception as exc:
    status('failed',error=str(exc))
    raise
