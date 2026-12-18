#!/usr/bin/env python3
"""Apply an auditable hard attempt cap in memory; upstream file is unchanged."""
import argparse,hashlib,json,sys
from pathlib import Path
def bounded_source(text,limit):
    marker='    ### Initialise design\n'
    if text.count(marker)!=1: raise ValueError('Upstream loop marker changed')
    guard=("    if _cpu_prep_attempts >= "+str(limit)+":\n"
           "        print('Hard attempt cap reached', flush=True)\n"
           "        break\n"
           "    _cpu_prep_attempts += 1\n")
    return text.replace(marker,guard+marker)

def scheduled_source(text,limit,schedule):
    if len(schedule)!=limit: raise ValueError('Schedule length must equal attempt cap')
    for x in schedule:
        if type(x.get('seed')) is not int or not 0<=x['seed']<1000000: raise ValueError('Invalid seed')
        if type(x.get('length')) is not int or not 70<=x['length']<=90: raise ValueError('Invalid binder length')
    replacements={
        'seed = int(np.random.randint(0, high=999999, size=1, dtype=int)[0])':"seed = _pilot_schedule[_cpu_prep_attempts - 1]['seed']",
        'length = np.random.choice(samples)':"length = _pilot_schedule[_cpu_prep_attempts - 1]['length']",
        'str(trajectory_n)+" trajectories took: "':'str(_cpu_prep_attempts)+" trajectories took: "',
    }
    for before,after in replacements.items():
        if text.count(before)!=1: raise ValueError('Expected exactly one source marker: '+before)
        text=text.replace(before,after)
    return bounded_source(text,limit)

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--source',type=Path,required=True); ap.add_argument('--lock',type=Path,required=True); ap.add_argument('--max-attempts',type=int,default=2); ap.add_argument('--check-only',action='store_true')
    a,rest=ap.parse_known_args()
    if not 1<=a.max_attempts<=2: ap.error('This pilot permits 1 or 2 attempts')
    entry=a.source/'bindcraft.py'; lock=json.loads(a.lock.read_text())
    if hashlib.sha256(entry.read_bytes()).hexdigest()!=lock['bindcraft']['entrypoint_sha256']: raise SystemExit('BindCraft entrypoint differs from locked source')
    schedule=json.loads(Path(__file__).with_name('attempt-schedule.json').read_text())
    code=compile(scheduled_source(entry.read_text(),a.max_attempts,schedule),str(entry),'exec')
    if a.check_only: print('Source hash and bounded-loop syntax: PASS'); sys.exit(0)
    sys.path.insert(0,str(a.source.resolve())); sys.argv=[str(entry)]+rest
    helper=a.source/'functions/colabdesign_utils.py'
    if hashlib.sha256(helper.read_bytes()).hexdigest() not in {'8bdbc60d71f9d8bece1d3d463c90631b39d8089a7f73d21e1261428372bca56c','151af44170f1450c01144d6a3b4f1becc7dfea86ba37eb0d3ee0c158d9e667d9'}:
        raise SystemExit('BindCraft helper differs from reviewed source')
    import colabdesign.af.design as afdesign, colabdesign.af.utils as afutils
    for module,expected in [(afdesign,'80b0b52e8b2a5f0042c89ed373f0d22c97435b4a3b6f2150949424b3d0c03e61'),(afutils,'e82b9e252c62e5711f2091be3816cee9229fe4c256de549dfb58fc237272c6c1')]:
        if hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest()!=expected:
            raise SystemExit('ColabDesign differs from reviewed source: '+module.__name__)
    import functions.colabdesign_utils as cu
    from stagegreedy import install
    original_factory=cu.mk_afdesign_model
    factory_index=[0]
    def instrumented_factory(*args,**kwargs):
        model=original_factory(*args,**kwargs)
        if kwargs.get('protocol')=='binder':
            import os
            item=schedule[factory_index[0]];factory_index[0]+=1
            label='TL1A_l'+str(item['length'])+'_s'+str(item['seed'])
            install(model,Path(os.environ['BC_OUTPUT'])/'stage-snapshots'/label,restore_stage_best=False,geometry_guard=True)
        return model
    cu.mk_afdesign_model=instrumented_factory
    import functions as native_functions, os
    from validation_diagnostics import instrument
    native_functions.predict_binder_complex=instrument(native_functions.predict_binder_complex,Path(os.environ['BC_OUTPUT'])/'validation-diagnostics')
    exec(code,{'__name__':'__main__','__file__':str(entry.resolve()),'_cpu_prep_attempts':0,'_pilot_schedule':schedule})
