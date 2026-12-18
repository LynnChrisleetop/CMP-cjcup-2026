from pathlib import Path
import gzip,json,subprocess,hashlib
from Bio import SeqIO
r=Path(__file__).resolve().parent
n=r/'novelty';n.mkdir(exist_ok=True)
refs=n/'swissprot.fasta'
count=0
with gzip.open(r/'sources/swissprot-rest.fasta.gz','rt') as f,refs.open('w') as o:
 for rec in SeqIO.parse(f,'fasta'):
  if True:
   SeqIO.write(rec,o,'fasta');count+=1
(n/'swissprot-db-metadata.json').write_text(json.dumps({'protein_records':count,'source':'https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28reviewed%3Atrue%29','source_sha256':hashlib.sha256((r/'sources/swissprot-rest.fasta.gz').read_bytes()).hexdigest(),'scope':'UniProtKB reviewed protein sequences, release 2026_04; not an exhaustive known TL1A binder or official frozen novelty reference database'},indent=2))
cmd=[str(r/'tools/mmseqs/bin/mmseqs'),'easy-search',str(r/'candidates-and-controls.fasta'),str(refs),str(n/'swissprot-hits.tsv'),str(n/'swissprot-tmp'),'--threads','8','-s','7.5','--max-seqs','5000','--mask','0','--comp-bias-corr','0','-e','100','--format-output','query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qaln,taln']
(n/'swissprot-command.json').write_text(json.dumps(cmd,indent=2))
with (n/'swissprot-search.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
print('SWISSPROT COMPLETE',count,flush=True)
