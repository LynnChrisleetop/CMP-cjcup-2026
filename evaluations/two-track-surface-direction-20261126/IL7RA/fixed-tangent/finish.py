from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser

work=Path(__file__).resolve().parent
project=work.parents[3]
old=project/'evaluations/two-track-motif-epitope-20261125/IL7RA'
prereg=json.loads((work/'alternate-preregister.json').read_text())
gate=prereg['geometry_gate']
audit=json.loads((work/'surface-audit.json').read_text())
model_parser=PDBParser(QUIET=True)
anchors=set(prereg['patch']['anchors_uniprot'])
groups=[set(x) for x in prereg['patch']['contact_clusters']]
previous=[set(x) for x in audit['prior_footprints'].values()]
glycans=audit['protected_glyco_uniprot']

def read(name,default=None):
    path=work/name
    return json.loads(path.read_text()) if path.exists() else default

def write(name,data):
    p=work/name
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(p)

def coords(atoms):
    return np.array([atom.coord for atom in atoms if atom.element not in ('H','D')])

def check(observation):
    ident=observation['candidate']
    seed=observation['seed']
    file=work/f'inference/seed{seed}/{ident}/model.pdb'
    model=model_parser.get_structure(ident,file)[0]
    target=model['A']
    binder=model['D']
    binder_x=coords(binder.get_atoms())
    sites={r.id[1]+20 for r in target if cdist(coords(r.get_atoms()),binder_x).min()<=gate['anchor_hit_A_heavy']}
    pairs={p:sorted(r.id[1] for r in binder if cdist(coords(target[p-20].get_atoms()),
                                                  coords(r.get_atoms())).min()<=gate['anchor_hit_A_heavy'])
           for p in sorted(sites&anchors)}
    groups_support=[set().union(*(set(pairs[i]) for i in g if i in pairs)) for g in groups]
    distinct_groups=all(groups_support) and len(set().union(*groups_support))>=2
    max_jaccard=max(len(sites&s)/max(1,len(sites|s)) for s in previous)
    clearances={str(i):float(cdist([target[i-20]['ND2'].coord],binder_x).min()) for i in glycans}
    pairwise=read('model-records.json',[])
    meta=next(x for x in pairwise if x['id']==ident and x['seed']==seed)
    return {'id':ident,'seed':seed,'target_anchor_hits':sorted(anchors&sites),
            'binder_contact_positions_by_anchor':pairs,'distributed_contacts_preserved':distinct_groups,
            'max_archived_footprint_jaccard':max_jaccard,'site_ND2_clearance_A':clearances,
            'tag_terminal_min_clearance_A':float(cdist([target[219]['C'].coord],binder_x).min()),
            'source_pose':observation['pose_to_source'],'raw_hard_overlap_count':observation['hard_overlaps'],
            'repeat_pose':observation['pose_to_screen'],'directional_scores':meta['scores'],
            'contact_PAE':meta['contact_PAE'],
            'alternate_patch_confirmed':len(pairs)>=gate['min_anchor_hits'] and distinct_groups and
                 max_jaccard<=gate['max_previous_footprint_jaccard'] and not observation['hard_overlaps']}

def main():
    result=read('decisions.json',{})
    assert result.get('stage')=='complete',result
    model_results=[check(o) for o in result.get('observations',[])]
    prereg_round=json.loads((work.parents[1]/'preregister.json').read_text())
    holdouts=set(prereg_round['holdout_seeds'])
    eligible=[q['id'] for q in result['qualified'] if all(any(
        row['seed']==s and row['id']==q['id'] and row['alternate_patch_confirmed']
        for row in model_results) for s in holdouts)]
    states=read('stage-counts.json',{})
    shape_failures={}
    for row in read('geometry.json',[]):
        for reason in row.get('rejection_reasons',[]):
            shape_failures[reason]=shape_failures.get(reason,0)+1
    states.update(full_screened=len({x['id'] for x in model_results if x['seed']==prereg_round['screen_seed']}),
                  full_holdout_candidate_count=len({x['id'] for x in model_results if x['seed'] in holdouts}),
                  robust_alternate_for_property=len(eligible),geometry_rejection_counts=shape_failures)
    archival=json.loads((old/'branch-summary.json').read_text())
    write('alternate-qualified-filtered.json',eligible)
    write('alternate-results.json',{'stage':'complete','measurement_counts':states,'eligible_for_property':eligible,
         'geometry_controls':'archival D2 failed representative + recent full target archives',
         'previous_D2_source':str(old/'branch-summary.json'),
         'previous_control_matches_current_sequence':False,'current_control':'il7_long_design_7_1',
         'current_observations':model_results})
    write('stage-counts.json',states)
    print(json.dumps(states))

if __name__=='__main__':
    main()

