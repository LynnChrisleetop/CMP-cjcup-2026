from pathlib import Path
import subprocess,sys,json,re,os,hashlib
from Bio.SeqUtils.ProtParam import ProteinAnalysis
E=Path.cwd();w=E/'il7ra-independent-pilot-20261125'
t='IL7RA';D=w/'seed46-backup-preflight';D.mkdir(exist_ok=True)
cid='il7_boltz_independent_design_3_0'
seq=json.loads((w/'inputs/sequences.json').read_text())[cid]
assert set(seq)<=set('ACDEFGHIKLMNPQRSTVWY') and 'C' not in seq and not re.search('N[^P][ST]',seq)
fa=D/'candidate.fasta';fa.write_text(f'>{cid}\n{seq}\n')
x=ProteinAnalysis(seq);(D/'properties.json').write_text(json.dumps(dict(length=len(seq),sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),GRAVY=x.gravy(),pI=x.isoelectric_point(),instability_proxy=x.instability_index(),terminal_tag='not_added'),indent=2))
template=E/'il7ra-holdout-20261125/risk/il7_long_design_7_1/graft54.py'
f=w/'seed46'/cid/'model.pdb'
assert f.is_file()
s=template.read_text().replace("out=r/'ESM54-N182'","out=r/'N182-seed46'").replace('for seed in [54]:','for seed in [46]:').replace('len(b) in (91,93)','76<=len(b)<=96')
lo=s.index(' f=Path');hi=s.index(chr(10),lo)
s=s[:lo]+' f=Path('+repr(str(f))+')'+s[hi:]
g=D/'graft46.py';g.write_text(s)
with (D/'graft46.log').open('w') as log:subprocess.run([sys.executable,str(g)],cwd=D,stdout=log,stderr=subprocess.STDOUT,check=True)
a=json.loads((D/'N182-seed46/summary.json').read_text())[0]
gly=a['target_and_binder_compatible']>0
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
(D/'local-preflight.json').write_text(json.dumps(dict(candidate=cid,glycan_seed46_compatible=gly,reference_search=result,official_novelty='unverified'),indent=2))
print(t,gly,{k:v['exact_high_coverage'] for k,v in result.items()})
