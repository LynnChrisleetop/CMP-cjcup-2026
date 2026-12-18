from portfolio_geometry import read, save, r
rows=read(r/'pre-screen.json')
p=r/'novelty.json'
matches={rec['candidate']:rec['decision'] for rec in read(p)['candidates']} if p.is_file() else {}
panel=[]
for q in rows:
    q['novelty_decision']=matches.get(q['id'],'not_run')
    if q.get('geometry_pass') and q['novelty_decision']=='no_conflict_with_available_local_refs':
        panel.append(q)
save(r/'annotated-sequences.json',rows)
save(r/'panel.json',panel)
print(len(panel),'nonduplicate sequences meeting geometry and local novelty')
