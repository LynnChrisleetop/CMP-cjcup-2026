from pathlib import Path
import subprocess,sys,json,re,os,hashlib
from Bio.SeqUtils.ProtParam import ProteinAnalysis
E=Path.cwd();w=E/'two-track-symmetry-review-20261125';d=w/'backup-preflight';d.mkdir(exist_ok=True)
t=sys.argv[1];D=d/t;D.mkdir(exist_ok=True)
cid={'TL1A':'tl1a_surface_followup_1','IL7RA':'il7ra_surface_followup_1'}[t]
seq=json.loads((w/t/'refold/inputs/sequences.json').read_text())[cid]
assert set(seq)<=set('ACDEFGHIKLMNPQRSTVWY') and 'C' not in seq and not re.search('N[^P][ST]',seq)
fa=D/'candidate.fasta';fa.write_text(f'>{cid}\n{seq}\n')
x=ProteinAnalysis(seq);(D/'properties.json').write_text(json.dumps(dict(length=len(seq),sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),GRAVY=x.gravy(),pI=x.isoelectric_point(),instability_proxy=x.instability_index(),terminal_tag='not_added'),indent=2))
s=(w/'glycan59'/cid/'graft.py').read_text()
f=E/f'two-track-surface-followup-20261125/{t}/refold/seed56'/cid/'model.pdb'
assert f.is_file()
if t=='TL1A':
 s=s.replace('[59]','[56]')
 lo=s.index('    source=');hi=s.index(chr(10),lo);s=s[:lo]+'    source=Path('+repr(str(f))+')'+s[hi:]
 for k in ('4BYH','3SGK','5FJI','6ZR4'):
  a=D/(k+'.pdb')
  if not a.exists():a.symlink_to((w/'glycan59'/cid/a.name).resolve())
else:
 s=s.replace("out=r/'N182'","out=r/'N182-seed56'").replace('[59]','[56]')
 lo=s.index(' f=Path');hi=s.index(chr(10),lo);s=s[:lo]+' f=Path('+repr(str(f))+')'+s[hi:]
g=D/'graft56.py';g.write_text(s)
with (D/'graft56.log').open('w') as log:subprocess.run([sys.executable,str(g)],cwd=D,stdout=log,stderr=subprocess.STDOUT,check=True)
if t=='TL1A':
 a=json.loads((D/'expanded-seed56-joint.json').read_text());gly=all(v['binder_clashes']==v['target_clashes']==0 for v in a['representatives'].values())
else:
 a=json.loads((D/'N182-seed56/summary.json').read_text())[0];gly=a['target_and_binder_compatible']>0
p=E/'TL1A/developability-novelty-v11-20261118';ref=p/'novelty'
patent=ref/'patent-supplement.fasta' if t=='TL1A' else E.parent/'runs/IL7RA/interface-n182-20261122/patents/references.fasta'
dbs={'pdb':ref/'pdb-proteins.fasta','swissprot':ref/'swissprot.fasta','patent':patent}
result={}
for name,x in dbs.items():
 assert x.is_file()
 out=D/(name+'-hits.tsv')
 cmd=[str(p/'tools/mmseqs/bin/mmseqs'),'easy-search',str(fa),str(x),str(out),str(D/(name+'-tmp')),'--threads','4','-s','7.5','--max-seqs','5000','--mask','0','--comp-bias-corr','0','-e','100','--format-output','query,target,fident,qstart,qend,qlen,alnlen']
 with (D/(name+'.log')).open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=300)
 hits=[dict(target=z[1],identity=float(z[2]),coverage=(int(z[4])-int(z[3])+1)/int(z[5])) for l in out.read_text().splitlines() if len(z:=l.split('\t'))==7]
 result[name]=dict(reference=str(x),best_covered_hit=max((v for v in hits if v['coverage']>=.8),key=lambda v:v['identity'],default=None),exact_high_coverage=sum(v['identity']>=.99999 and v['coverage']>.9 for v in hits))
(D/'local-preflight.json').write_text(json.dumps(dict(candidate=cid,glycan_seed56_compatible=gly,reference_search=result,official_novelty='unverified'),indent=2))
print(t,gly,{k:v['exact_high_coverage'] for k,v in result.items()})
