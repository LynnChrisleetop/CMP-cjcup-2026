from pathlib import Path
import csv,hashlib,json,os,runpy,subprocess,sys,time
import numpy as np
w=Path(__file__).resolve().parent;e=w.parent;p=e.parent
os.chdir(e)
def status(s,**kw):
 f=w/'postcheck.tmp';f.write_text(json.dumps(dict(stage=s,**kw),indent=2));f.replace(w/'postcheck-status.json')
try:
 status('waiting_seed59')
 pid=(w/'worker.pid').read_text().strip()
 while not (w/'COMPLETE').exists():
  f=Path('/proc')/pid/'stat'
  if not f.exists() or f.read_text().rsplit(')',1)[1].split()[0]=='Z':raise RuntimeError('seed59 worker exited without COMPLETE')
  time.sleep(15)
 rows=list(csv.DictReader((w/'seed59-registry.tsv').open(),delimiter='\t'))
 assert len(rows)==5 and {r['seed'] for r in rows}=={'59'}
 paths=[]
 for r in rows:
  src=Path(r['source']);j=json.loads(src.read_text())
  assert j['seed']==59 and j['samples']==1 and j['templates']==False
  assert (src.parent/'model.pdb').is_file() and (src.parent/'confidence-native.npz').is_file()
  expected={'TL1A':'5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0','IL7RA':'c4630ca68e05214c08207c09e0913d788d6e05f8a0a7a52c9d615281c004ecba'}[r['target']]
  assert j['msa_sha256']==expected
  paths.extend([src,src.with_name('model.pdb'),src.with_name('confidence-native.npz')])
 status('checking_pose_and_properties')
 ns=runpy.run_path(str(w/'review-waves.py'))
 a=ns['data'];get=ns['read'];metric=ns['metrics']
 sources={'tl1a_surface_followup_1':56,'tl1a_surface_expansion_5':57,'il7ra_surface_followup_1':56}
 outcomes=[]
 for r in a:
  cid=r['candidate']
  if r['seed']!=59 or cid not in sources:continue
  prior=next(x for x in a if x['candidate']==cid and x['seed']==sources[cid])
  f=Path(r['source']).with_name('model.pdb')
  old=Path(prior['source']).with_name('model.pdb')
  maps=metric(get(old)[0],get(f)[0])
  good=[x for x in maps if x['target_core_rmsd_A']<=3]
  best=min(good,key=lambda x:(-x['contact_jaccard'],x['binder_pose_rmsd_A'])) if good else None
  reproducible=bool(best and best['contact_jaccard']>=.6 and best['binder_pose_rmsd_A']<=3 and r['same_pose'] and prior['same_pose'])
  score_ok=reproducible and min(r['delta_best'],prior['delta_best'])>=.02
  property_ok=reproducible and min(r['delta_best'],prior['delta_best'])>=-.02 and max(r['delta_hydro_pp'],prior['delta_hydro_pp'])<0
  q=dict(candidate=cid,target=r['target'],seed59=r['best_pair_min'],prior_seed=prior['seed'],seed59_delta=r['delta_best'],prior_delta=prior['delta_best'],seed59_hydrophobic_delta_pp=r['delta_hydro_pp'],prior_hydrophobic_delta_pp=prior['delta_hydro_pp'],cross_seed=best,score_pass=score_ok,property_pass=property_ok,hard_clashes=r['hard_clashes'])
  if (score_ok or property_ok) and r['hard_clashes']==0:
   d=w/'glycan59'/cid;d.mkdir(parents=True,exist_ok=True)
   if r['target']=='TL1A':
    tpl=e/'tl1a-rfd4-comparison-20261125/fixed_2'
    s=(tpl/'graft.py').read_text().replace('[46,54]','[59]')
    for k in ('4BYH','3SGK','5FJI','6ZR4'):
     a_path=d/(k+'.pdb')
     if not a_path.exists():a_path.symlink_to((tpl/a_path.name).resolve())
    lo=s.index('    source=');hi=s.index(chr(10),lo);s=s[:lo]+'    source=Path('+repr(str(f))+')'+s[hi:]
   else:
    tpl=e/'il7ra-holdout-20261125/risk/il7_long_design_7_1/graft54.py'
    s=tpl.read_text().replace("out=r/'ESM54-N182'","out=r/'N182'")
    lo=s.index('for seed in [');hi=s.index(' m=parser',lo)
    s=s[:lo]+"for seed in [59]:\n f=Path("+repr(str(f))+")\n"+s[hi:]
   g=d/'graft.py';g.write_text(s)
   with (d/'graft.log').open('w') as out:subprocess.run([sys.executable,str(g)],cwd=d,stdout=out,stderr=subprocess.STDOUT,check=True)
   if r['target']=='TL1A':
    joint=d/'expanded-seed59-joint.json';g=json.loads(joint.read_text());paths.append(joint)
    q['glycan_pass']=all(v['binder_clashes']==v['target_clashes']==0 for v in g['representatives'].values())
   else:
    joint=d/'N182/summary.json';g=json.loads(joint.read_text())[0];paths.append(joint)
    q['glycan_pass']=g['target_and_binder_compatible']>0
    m=ns['parser'].get_structure('x',f)[0]
    tail=list(m['A'])[-1]['C'].coord
    q['C_terminal_to_binder_A']=float(min(np.linalg.norm(a.coord-tail) for a in m['D'].get_atoms() if a.element!='H'))
  q['decision']='candidate_for_draft_review' if q.get('glycan_pass') else 'keep_internal'
  outcomes.append(q)
 out=w/'seed59-decisions.json';out.write_text(json.dumps(outcomes,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
 paths+= [out,w/'seed59-registry.tsv',w/'surface-retrospective.json']
 (w/'seed59-SHA256SUMS').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+str(f)+'\n' for f in paths))
 status('complete',reviews=len(outcomes),draft_review=[x['candidate'] for x in outcomes if x['decision']=='candidate_for_draft_review'])
except Exception as exc:
 status('failed',error=str(exc));raise
