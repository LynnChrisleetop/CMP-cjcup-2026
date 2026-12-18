from pathlib import Path
import gzip,json,subprocess,hashlib
from Bio import SeqIO
r=Path(__file__).resolve().parent
n=r/'novelty';n.mkdir(exist_ok=True)
refs=n/'pdb-proteins.fasta'
count=0
with gzip.open(r/'sources/pdb_seqres.txt.gz','rt') as f,refs.open('w') as o:
 for rec in SeqIO.parse(f,'fasta'):
  if 'mol:protein' in rec.description:
   SeqIO.write(rec,o,'fasta');count+=1
(n/'pdb-db-metadata.json').write_text(json.dumps({'protein_records':count,'source':'https://files.rcsb.org/pub/pdb/derived_data/pdb_seqres.txt.gz','source_sha256':hashlib.sha256((r/'sources/pdb_seqres.txt.gz').read_bytes()).hexdigest(),'scope':'PDB deposited protein sequences; not an exhaustive known TL1A binder or official frozen novelty reference database'},indent=2))
cmd=[str(r/'tools/mmseqs/bin/mmseqs'),'easy-search',str(r/'candidates-and-controls.fasta'),str(refs),str(n/'pdb-hits.tsv'),str(n/'mmseqs-tmp'),'--threads','8','-s','7.5','--max-seqs','5000','--mask','0','--comp-bias-corr','0','-e','100','--format-output','query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qaln,taln']
(n/'pdb-command.json').write_text(json.dumps(cmd,indent=2))
with (n/'pdb-search.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
print('PDB COMPLETE',count,flush=True)
