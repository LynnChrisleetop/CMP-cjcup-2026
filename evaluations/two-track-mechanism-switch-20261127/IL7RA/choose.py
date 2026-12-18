from pathlib import Path
from portfolio_geometry import read,save,r,load,ca,similarity
p=r/'geometry-pass-novelty.json'
novelty={x['candidate']:x['decision'] for x in read(p)['candidates']} if p.is_file() else {}
rows=read(r/'inverse-proposals.json')
def rank(q):return (q['inverse_score'] if q['inverse_score'] is not None else 100.,q['id'])
panel=[]
for q in sorted(rows,key=rank):
    q['novelty_decision']=novelty.get(q['id'],'pending')
    if q['novelty_decision']!='no_conflict_with_available_local_refs':
        continue
    x=ca(load(q['source'])['D'])
    if any((m:=similarity(x,ca(load(a['source'])['D'])))['aligned_fraction']>=.80 and m['rmsd_A'] is not None and m['rmsd_A']<=2 for a in panel):
        continue
    panel.append(q)
save(r/'annotated-sequences.json',rows)
save(r/'panel.json',panel[:2])
print('inverse proposals',len(rows),'nominees',len(panel[:2]))
