
import re,json,collections
from pathlib import Path
from html.parser import HTMLParser
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent
alphabet='ACDEFGHIKLMNPQRSTVWY'
class Extract(HTMLParser):
 def __init__(self):super().__init__();self.data=[]
 def handle_data(self,s):self.data.append(s)
refs={};stats={}
for item in json.loads((r/'index.json').read_text()):
 n=item['id'];h=r/(n+'.html');pdf=r/(n+'.txt')
 found=[]
 if h.exists():
  ex=Extract();ex.feed(h.read_text())
  for i,s in enumerate(ex.data):
   for match in re.finditer(r'(?<![A-Za-z])(?:['+alphabet+r']{12,}\s+)*['+alphabet+r']{12,}(?![A-Za-z])',s):
    x=''.join(match.group().split())
    if set(x)<=set('ACGT') or len(x)>1500:continue
    found.append((x,f'html-node-{i}',None))
 if pdf.exists():
  text=pdf.read_text()
  for block in re.split(r'<\s*210\s*>',text)[1:]:
   parts=re.split(r'<\s*400\s*>',block,maxsplit=1)
   if len(parts)!=2:continue
   head,tail=parts
   m=re.search(r'(?:TYPE\s*:?\s*PRT)',head)
   nseq=re.search(r'SEQ\s+ID\s+NO\s*:?\s*(\d+)',head)
   length=re.search(r'LENGTH\s*:\s*(\d+)',head)
   if not(m and nseq and length):continue
   tokens=re.findall(r'\b(?:Ala|Cys|Asp|Glu|Phe|Gly|His|Ile|Lys|Leu|Met|Asn|Pro|Gln|Arg|Ser|Thr|Val|Trp|Tyr)\b',tail)
   v=seq1(''.join(tokens))
   if len(v)==int(length[1]) and len(v)>=5:found.append((v,'ST25-PRT',int(nseq[1])))
 stats[n]=dict(extracted_records=len(found),validated_ST25_prt=sum(t[1]=='ST25-PRT' for t in found),HTML_fragments=sum(t[1].startswith('html') for t in found),pdf_text_chars=pdf.stat().st_size if pdf.exists() else 0)
 for seq,source,seqid in found:
  refs.setdefault(seq,[]).append(dict(patent=n,source=source,SEQ_ID=seqid))
(r/'coverage.json').write_text(json.dumps(stats,indent=2))
assert len(refs)>=20
ref_list=list(refs)
(r/'references.fasta').write_text(''.join(f'>p{i:05d}\n{s}\n' for i,s in enumerate(ref_list,1)))
(r/'reference-map.json').write_text(json.dumps({f'p{i:05d}':refs[s] for i,s in enumerate(ref_list,1)},indent=2))
seqs=json.loads((r.parent/'proposals.json').read_text());al=PairwiseAligner();al.mode='local';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
res=[]
for x in seqs:
 s=x['sequence'];hits=[]
 for i,t in enumerate(ref_list,1):
  k=al.align(s,t)[0]
  r0,r1=k.coordinates
  cov=(r0[-1]-r0[0])/len(s)
  if cov<.5:continue
  count=k.counts()
  identity=count.identities/(count.identities+count.mismatches+count.gaps)
  hits.append(dict(reference=f'p{i:05d}',identity=identity,query_coverage=cov,provenance=refs[t][:4]))
 hits.sort(key=lambda z:-z['identity'])
 res.append(dict(id=x['id'],best_at_80pct=next((z for z in hits if z['query_coverage']>=.8),None),alerts=[z for z in hits if z['query_coverage']>=.8 and z['identity']>.7]))
(r/'novelty-report.json').write_text(json.dumps(dict(reference_count=len(refs),sources=stats,results=res,limits='Mixed patent protein sequences and extractable fragments. Text and sequence-listing coverage is incomplete. The exact organizer library was not checked.'),indent=2))
print(len(refs),stats,[(x['id'],len(x['alerts']),(x['best_at_80pct'] or {}).get('identity')) for x in res])
