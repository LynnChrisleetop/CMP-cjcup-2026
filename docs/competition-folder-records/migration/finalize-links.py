import pathlib,json,os
r=pathlib.Path(__file__).parent.parent;m=r/'migration'
v=json.loads((m/'verification.json').read_text())
assert v['passed'], 'Full verification must pass first'
items=[json.loads(s) for s in (r/'opt/competition-migration-20261116/evidence/source-manifest.jsonl').open()]
changes=[]
for x in items:
 if x['type']!='symlink' or not x['path'].startswith('personal/DPcompetition/') or not x['target'].startswith('/'):continue
 p=r/x['path'];t=r/x['target'].lstrip('/')
 assert t.exists(), str(t)
 new=os.path.relpath(t,p.parent)
 assert p.is_symlink() and os.readlink(p) in [x['target'],new], str(p)
 if os.readlink(p)!=new:
  tmp=p.with_name(p.name+'.migration-link-tmp')
  assert not os.path.lexists(tmp),str(tmp)
  tmp.symlink_to(new);os.replace(tmp,p)
 assert p.exists(), str(p)
 changes.append({'path':x['path'],'original_target':x['target'],'new_target':new,'exists':p.exists()})
(m/'symlink-rebase.json').write_text(json.dumps(changes,ensure_ascii=False,indent=2))
print(json.dumps({'rebased':len(changes),'all_exist':all(x['exists'] for x in changes)}))
