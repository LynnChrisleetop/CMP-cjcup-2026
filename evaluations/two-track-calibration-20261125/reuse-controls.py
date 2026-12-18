import hashlib,json,sys,time
from pathlib import Path

root=Path(__file__).resolve().parent
bridge=root/'bridge'
profiles=json.loads((bridge/'profiles.json').read_text())
decisions=json.loads((bridge/'profile-decisions.json').read_text())
target=sys.argv[1]
meta={}
if target=='IL7RA':
    src=root/'IL7RA-surface/inference'
    dest=root/'independent/IL7RA'
else:
    src=root/'independent/TL1A'
    dest=root/'TL1A-interface/inference'
cid=profiles['bridge_ids'][target][0]
profile=decisions[target]['profile']
expected=profiles['profiles'][profile]
seeds=(profiles['screen_seed'],*profiles['holdout_seeds'])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify_and_link(seed):
    source=src/f'seed{seed}'/cid
    result=source/'result.json'
    if not result.exists():return False
    r=json.loads(result.read_text())
    assert (r['id'],r['seed'],r['loops'],r['sampling_steps'],r['executed_sampling_steps'],r['protocol'])==(
        cid,seed,expected['loops'],expected['schedule_entries'],expected['executed_steps'],profile)
    assert r['samples']==1 and not r['templates'] and r['binder_msa']=='query only'
    assert r['gpu']==profiles['device'] and r['msa_sha256']==sha(bridge/target/'inputs/target.a3m')
    assets=('model.pdb','model.cif','confidence-native.npz','schedule-trace.json','model_10_10.txt')
    assert all((source/file).stat().st_size>0 for file in assets)
    destination=dest/f'seed{seed}'/cid
    if not destination.exists():
        destination.parent.mkdir(parents=True,exist_ok=True)
        destination.symlink_to(source.resolve(),target_is_directory=True)
    if destination.is_symlink() and destination.resolve()==source.resolve():
        meta[seed]=dict(source=str(source),destination=str(destination),result_sha256=sha(result),profile=profile)
        return True
    return bool(destination.exists())

deadline=time.monotonic()+3600
while True:
    for seed in seeds:
        if seed not in meta:
            verify_and_link(seed)
    if target=='IL7RA':
        break
    st=src/'validation-state.json'
    if st.exists() and json.loads(st.read_text())['stage'] in ('complete','failed'):
        break
    if time.monotonic()>=deadline:
        break
    time.sleep(5)
(root/f'control-reuse-{target}.json').write_text(json.dumps(meta,indent=2)+'\n')
print(target,len(meta))
