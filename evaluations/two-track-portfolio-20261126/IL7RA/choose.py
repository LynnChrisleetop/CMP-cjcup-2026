import csv,hashlib,sys
import numpy as np
from portfolio_geometry import r,ev,cal,load,seq,evaluate,read,save,similarity,ca,plans
archive=read(r/'archival-audit.json')
approved=[a for a in archive if a['geometry_pass']]
drafts=list(csv.DictReader((ev.parent/'submissions/IL7RA/20261126_v13/candidate_mapping.tsv').open(),delimiter='\t'))
base={q['name'] for q in drafts}
known_paths={i:cal/'IL7RA-surface/inference/seed62'/i/'model.pdb'
    for i in ('il7_long_design_7_1','il7_boltz_independent_design_3_0')}
previous={q:ca(load(p)['D']) for q,p in known_paths.items()}
for a in archive:
    previous[a['family']]=ca(load(a['source'])['D'])
novelty_file=r/'geometry-pass-novelty.json'
novelty={x['candidate']:x['decision'] for x in read(novelty_file)['candidates']} if novelty_file.is_file() else {}
results=[]
for arm in ('verified-face','alternative-D1'):
    source=r/arm/'outputs/intermediate_designs_inverse_folded'
    for file in sorted(source.glob('design_*.cif')):
        native=load(file)
        bind=[c for c in native if 40<=len(c)<=100]
        assert len(bind)==1,[len(c) for c in native]
        b=bind[0]
        spec=plans[arm]
        e=dict(id='il7ra_pf_'+('vf' if arm=='verified-face' else 'd1')+'_'+file.stem,sequence=seq(b),
               native=str(file),native_binder_chain=b.id,alignment_core_uniprot=spec['alignment_core_uniprot'],
               groups=spec['zones_uniprot'],family=f'{arm}:{file.stem.rsplit("_",1)[0]}',cohort=arm)
        q=evaluate(e)
        if q['geometry_pass']:
            q['novelty_decision']=novelty.get(q['id'],'pending')
            xx=ca(load(q['source'])['D'])
            q['backbone_similarity_archives']={k:similarity(xx,v) for k,v in previous.items()}
            q['existing_family_match']=[k for k,v in q['backbone_similarity_archives'].items()
                if v['aligned_fraction']>=.8 and v['rmsd_A'] is not None and v['rmsd_A']<=2]
        results.append(q)
save(r/'generation-geometry.json',results)
unique=set()
staged=approved.copy()
for q in sorted(results,key=lambda q:(q['cohort'], -q['multi_conformer_support'],-q['geometry']['binder_backbone_burial_A2'])):
    if not q['geometry_pass'] or q.get('existing_family_match') or q['family'] in unique or q.get('novelty_decision') in {'conflict_review','reference_identity_review'}:
        continue
    coords=ca(load(q['source'])['D'])
    overlaps=[]
    for incumbent in staged:
        match=similarity(coords,ca(load(incumbent['source'])['D']))
        if match['aligned_fraction']>=.8 and match['rmsd_A'] is not None and match['rmsd_A']<=2:
            overlaps.append(incumbent['id'])
    if overlaps:continue
    unique.add(q['family'])
    staged.append(q)
save(r/'panel.json', staged[:8])
seeded={}
for q in staged[:8]:
    if q.get('previous_fold',{}).get('passed'):
        seeded[q['id']]=dict(**q['previous_fold'],source_seed='historical single-chain reused, not counted as new')
folder=r/'monomer'
folder.mkdir(exist_ok=True)
past=read(folder/'results.json') if (folder/'results.json').exists() else {}
save(folder/'results.json',{**seeded,**past})
print('generated',len(results),'geometry_pass',sum(a['geometry_pass'] for a in results),'approved archive',[a['id'] for a in approved],
      'monomer entry panel',[q['id'] for q in staged[:8]])
