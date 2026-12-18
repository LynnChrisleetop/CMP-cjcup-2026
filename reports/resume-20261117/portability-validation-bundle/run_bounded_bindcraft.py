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
if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--source',type=Path,required=True); ap.add_argument('--lock',type=Path,required=True); ap.add_argument('--max-attempts',type=int,default=2); ap.add_argument('--check-only',action='store_true')
    a,rest=ap.parse_known_args()
    if not 1<=a.max_attempts<=2: ap.error('This pilot permits 1 or 2 attempts')
    entry=a.source/'bindcraft.py'; lock=json.loads(a.lock.read_text())
    if hashlib.sha256(entry.read_bytes()).hexdigest()!=lock['bindcraft']['entrypoint_sha256']: raise SystemExit('BindCraft entrypoint differs from locked source')
    code=compile(bounded_source(entry.read_text(),a.max_attempts),str(entry),'exec')
    if a.check_only: print('Source hash and bounded-loop syntax: PASS'); sys.exit(0)
    sys.path.insert(0,str(a.source.resolve())); sys.argv=[str(entry)]+rest
    exec(code,{'__name__':'__main__','__file__':str(entry.resolve()),'_cpu_prep_attempts':0})
