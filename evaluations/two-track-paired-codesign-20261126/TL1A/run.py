from pathlib import Path
from Bio.PDB import PDBParser
import os
import sys
import numpy as np

work = Path(__file__).resolve().parent
evaluations = work.parents[1]
legacy = evaluations / 'two-track-surface-direction-20261126'
sys.path.insert(0,str(legacy))
import common as c

parent = evaluations/'two-track-clash-pose-20261126/TL1A'
tail = 'tl_dualmotif69_2_variant1_tail72'
fixed = 'tl_prospective_fixed_2'
ids = [fixed,tail]
matrix = [('history',seed) for seed in range(80,86)]+[('paper_schedule',seed) for seed in (84,85)]
config = dict(track='TL1A',matrix=matrix,ids=ids,first_checkpoint_after_history_seed=82,
              cutoff_hard_A=1.5,short_contact_reporting_A=2.2,
              parent_batch=str(parent),target_msa_sha256=c.sha(c.bridge/'TL1A/inputs/target.a3m'),
              predictor_sha256=c.sha(parent/'inference/predict.py'),runtime_commit=c.profiles['runtime_commit'],
              checkpoint_config_sha256=c.profiles['checkpoint_config_sha256'])
path = work/'preregister.json'
if not path.is_file():
    c.dump(path,config)
assert c.read(path)['matrix']==[list(row) for row in matrix]
sequence = c.read(parent/'inference/inputs/sequences.json')
selected = {i:sequence[i] for i in ids}
reference_folder=parent/'inference/seed75'/tail
reference, reference_coordinates = c.observation(reference_folder,'TL1A',tail,75,'history',selected[tail])
parser = PDBParser(QUIET=True)
rows = c.read(work/'model-records.json') if (work/'model-records.json').is_file() else []

def inspect(model, aligned):
    binder = model['D'][30]
    neighbors = {}
    for chain in 'ABC':
        target = model[chain][117]
        raw = float(np.linalg.norm(binder['NH1'].coord-target['OH'].coord))
        near = float(np.linalg.norm(binder['CA'].coord-target['CA'].coord))
        neighbors[chain] = dict(nh1_oh_A=raw,ca_A=near,mapped_chain=aligned['chain_map']['ABC'.index(chain)])
    return neighbors

def checkpoint():
    paired = [row for row in rows if row['id']==tail and row['seed'] in (80,81,82)]
    return dict(stage='checkpoint',exit_status=0,seed_count=len(paired),
                overlaps=sum(row['hard_overlaps']>0 for row in paired),
                same_site=sum(min(v['nh1_oh_A'] for v in row['monitored_atom_pair'].values())<1.5 for row in paired),
                poses_pass=sum(row['aligned_pose']['passed'] for row in paired),
                pairs=[dict(seed=row['seed'],deltas=row['score_deltas'],atom_dist_A=min(
                   v['nh1_oh_A'] for v in row['monitored_atom_pair'].values())) for row in paired])

def main():
    for profile,seed in matrix:
        if '--initial' in sys.argv and seed>82:
            break
        if '--resume' in sys.argv and seed<=82:
            continue
        out=work/profile
        out.mkdir(exist_ok=True)
        c.publish_inputs('TL1A',out,selected)
        assert c.sha(out/'inference/predict.py')==config['predictor_sha256']
        c.dump(work/'state.json',dict(stage='running',seed=seed,profile=profile,pid=os.getpid()))
        try:
            got=c.run(seed,ids,'TL1A',out,profile)
            control=got[fixed][0]
            for ident in ids:
                model_record,coords=got[ident]
                directory=c.evaluations/model_record['source']
                fields=dict(candidate_id=ident,config_path=str(path),config_sha256=c.sha(path),exit_status=0,
                            version=config['runtime_commit'])
                if ident==tail:
                    pose=c.design_pose(reference_coordinates,coords,'TL1A')
                    model=parser.get_structure('atom',directory/'model.pdb')[0]
                    fields.update(aligned_pose=pose,monitored_atom_pair=inspect(model,pose),
                                  score_deltas=c.score_deltas(model_record,control))
                summary=directory/'pair-summary.json'
                row=dict(model_record,summary_path=str(summary),**fields)
                c.dump(summary,row)
                rows[:]=[r for r in rows if not (r['id']==ident and r['profile']==profile and r['seed']==seed)]
                rows.append(row)
            c.dump(work/'model-records.json',rows)
        except Exception as exc:
            c.dump(work/'state.json',dict(stage='failed',seed=seed,profile=profile,error=str(exc),exit_status=1))
            raise
    if '--initial' in sys.argv:
        value=checkpoint()
        c.dump(work/'first-three-audit.json',value)
        c.dump(work/'state.json',value)
    else:
        c.dump(work/'state.json',dict(stage='complete',prediction_count=len(rows),exit_status=0))

if __name__=='__main__':
    main()
