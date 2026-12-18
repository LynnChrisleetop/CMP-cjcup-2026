from pathlib import Path
import json,subprocess,csv
from Bio.SeqUtils.ProtParam import ProteinAnalysis
r=Path(__file__).resolve().parent;p=r.parents[2];prev=p/'evaluations/TL1A/developability-novelty-v11-20261118'
seqs=json.loads((r/'sequences.json').read_text());out=r/'sequence-screen';out.mkdir(exist_ok=True)
rows=[]
for sid,s in seqs.items():
 x=ProteinAnalysis(s);rows.append({'id':sid,'length':len(s),'pI':x.isoelectric_point(),'charge_pH7_4':x.charge_at_pH(7.4),'GRAVY':x.gravy(),'instability_index_proxy':x.instability_index(),'Cys':s.count('C'),'NXS_NXT':any(s[i]=='N' and s[i+1]!='P' and s[i+2] in 'ST' for i in range(len(s)-2))})
(out/'sequence-properties.json').write_text(json.dumps(rows,indent=2))
for name,reference in [('pdb','pdb-proteins.fasta'),('swissprot','swissprot.fasta'),('patent','patent-supplement.fasta')]:
 cmd=[str(prev/'tools/mmseqs/bin/mmseqs'),'easy-search',str(r/'candidates.fasta'),str(prev/'novelty'/reference),str(out/(name+'-hits.tsv')),str(out/(name+'-tmp')),'--threads','8','-s','7.5','--max-seqs','5000','--mask','0','--comp-bias-corr','0','-e','100','--format-output','query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qaln,taln']
 with (out/(name+'.log')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
 print(name,'complete',flush=True)
summary=[]
for sid in seqs:
 if not sid.startswith('d20_v12_'):continue
 row={'id':sid}
 for db in ['pdb','swissprot','patent']:
  hits=[]
  for line in (out/(db+'-hits.tsv')).read_text().splitlines():
   c=line.split('\t')
   if c[0]!=sid:continue
   qcov=(int(c[5])-int(c[4])+1)/int(c[6])
   if qcov>=.8:hits.append({'identity':float(c[2]),'coverage':qcov,'target':c[1]})
  row[db]={'best':max(hits,key=lambda a:a['identity']) if hits else None,'high_similarity_alerts':[x for x in hits if x['identity']>.7]}
 summary.append(row)
(out/'novelty-summary.json').write_text(json.dumps({'rows':summary,'scope':'Same frozen downloaded public references as V11 local screen; official novelty remains pending. No official PASS inferred.'},indent=2))
print('ALL COMPLETE',flush=True)
