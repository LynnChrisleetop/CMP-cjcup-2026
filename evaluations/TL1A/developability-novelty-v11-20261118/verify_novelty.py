from pathlib import Path
import json,re,subprocess
from Bio import SeqIO
r=Path(__file__).resolve().parent;n=r/'novelty'
seqs=json.loads((r/'sequences.json').read_text())
patterns={}
for sid,seq in seqs.items():
 for i in range(len(seq)-73+1):patterns.setdefault(seq[i:i+73],set()).add(sid)
regex=re.compile('|'.join(patterns))
hits=[];counts={}
for name in ['pdb-proteins.fasta','swissprot.fasta','patent-supplement.fasta']:
 f=n/name
 if not f.exists():continue
 count=0
 for rec in SeqIO.parse(f,'fasta'):
  count+=1
  for m in regex.finditer(str(rec.seq)):
   hits.append({'database':name,'target':rec.id,'query_ids':sorted(patterns[m.group()]),'target_start_1based':m.start()+1,'exact_contiguous_length':73})
 counts[name]=count
(n/'exact73-scan.json').write_text(json.dumps({'records_scanned':counts,'hits':hits,'scope':'Exhaustive exact contiguous 73-aa window scan (>90% of 80-aa candidates); complementary to gapped MMseqs search, not official duplicate adjudication.'},indent=2))
d=n/'self-test';d.mkdir(exist_ok=True)
cmd=[str(r/'tools/mmseqs/bin/mmseqs'),'easy-search',str(r/'candidates-and-controls.fasta'),str(r/'candidates-and-controls.fasta'),str(d/'hits.tsv'),str(d/'tmp'),'--threads','2','-s','7.5','--mask','0','--comp-bias-corr','0','--format-output','query,target,fident,alnlen,qstart,qend,qlen']
with (d/'run.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
selfhits=[]
for line in (d/'hits.tsv').read_text().splitlines():
 c=line.split('\t')
 if c[0]==c[1] and float(c[2])==1 and c[4:]==['1','80','80']:selfhits.append(c[0])
assert set(selfhits)==set(seqs),(selfhits,list(seqs))
(d/'verification.json').write_text(json.dumps({'passed':True,'self_hits':selfhits,'segregated_from_real_reference_databases':True},indent=2))
print('exact scan and positive control complete',counts,len(hits),flush=True)
