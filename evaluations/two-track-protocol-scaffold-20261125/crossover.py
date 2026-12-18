import argparse
import csv
from scipy.spatial.distance import cdist
import numpy as np
import common as c

parser=argparse.ArgumentParser()
parser.add_argument('profile',choices=c.plan['crossover_profiles'])
profile=parser.parse_args().profile
ids=c.plan['crossover_candidate_ids']
parent_id,variant_id,other_id=ids
work=c.root/'crossover'/profile
baseline=c.evaluations/'two-track-motif-epitope-20261125'
with (c.project/'registry/candidates.tsv').open(newline='') as stream:
    registry={row['candidate_id']:row for row in csv.DictReader(stream,delimiter='\t')}
sequences={x:registry[x]['sequence'] for x in ids}
assert len(set(sequences.values()))==3
c.publish_inputs('TL1A',work,sequences)
reference_inputs=baseline/'TL1A/A/inference/seed66'
historical={cid:c.design_coordinates(dict(id=cid,source=reference_inputs/cid/'model.pdb',binder_chain='D'),'TL1A')
            for cid in (parent_id,variant_id)}
followup=c.evaluations/'two-track-symmetry-review-20261125/TL1A/refold/seed59/tl1a_surface_followup_1/model.pdb'
historical[other_id]=c.design_coordinates(dict(id=other_id,source=followup,binder_chain='D'),'TL1A')
geo_path=c.previous/'diagnostics/archive-diagnostics.py'
context={'__file__':str(geo_path)}
source=geo_path.read_text().split('\nif __name__',1)[0]
exec(compile(source,str(geo_path),'exec'),context)

def geometry(model):
    binder=[a for a in model['D'].get_atoms() if a.element not in ('H','D')]
    collisions=[]
    anchors=[]
    for label in 'ABC':
        target=[a for a in model[label].get_atoms() if a.element not in ('H','D')]
        distances=cdist([x.coord for x in binder],[x.coord for x in target])
        for i,j in zip(*np.where(distances<c.plan['hard_overlap_A'])):
            d,a=binder[i],target[j]
            collisions.append(dict(distance_A=float(distances[i,j]),
                   binder_residue=f'{d.parent.resname}{d.parent.id[1]}',binder_atom=d.name,chain=label,
                   target_residue=f'{a.parent.resname}{a.parent.id[1]}',target_uniprot=a.parent.id[1]+71,target_atom=a.name))
        for binder_pos,binder_atom in [(31,'NH1'),(55,'CB')]:
            br=list(model['D'])[binder_pos-1]
            tr=list(model[label])[116]
            if binder_atom in br and 'OH' in tr:
                anchors.append(dict(chain=label,binder_position=binder_pos,binder_atom=binder_atom,
                    target_position=117,target_uniprot=188,target_atom='OH',
                    distance_A=float(np.linalg.norm(br[binder_atom].coord-tr['OH'].coord))))
    surface=context['sasa'](model)[0]['isolated_binder']
    return dict(collisions=collisions,anchor_distances=anchors,hydrophobic_pct=surface['hydrophobic_pct'],
                patch_A2=surface['largest_patch']['area_A2'] if surface['largest_patch'] else 0.)

out=[]
for seed in c.plan['crossover_seeds']:
    c.dump(work/'state.json',dict(stage='predicting',profile=profile,seed=seed,
                                  done_seeds=[v['seed'] for v in out]))
    models=c.run(seed,ids,'TL1A',work,profile=profile)
    parent,parent_coordinates=models[parent_id]
    observations=[]
    for cid,(m,coords) in models.items():
        info=geometry(c.load_model(c.evaluations/m['source']/'model.pdb'))
        assert len(info['collisions'])==m['hard_overlaps'],(cid,seed)
        observations.append(dict(record=m,delta=c.score_deltas(m,parent),geometry=info,
            pose_to_matched_parent=c.design_pose(parent_coordinates,coords,'TL1A'),
            pose_to_historical=c.design_pose(historical[cid],coords,'TL1A')))
    out.append(dict(seed=seed,profile=profile,observations=observations))
    c.dump(work/'matrix.json',out)
    c.dump(work/'model-records.json',[x['record'] for result in out for x in result['observations']])
c.dump(work/'state.json',dict(stage='complete',profile=profile,results=sum(len(x['observations']) for x in out)))
