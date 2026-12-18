from pathlib import Path
import json,time,urllib.request,urllib.parse,tarfile,io,re,traceback,datetime
r=Path(__file__).resolve().parent
def state(stage,**kw):(r/'msa-status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
def request(path,data=None):
 op=urllib.request.build_opener(urllib.request.ProxyHandler({}))
 req=urllib.request.Request('https://api.colabfold.com/'+path,data=data,headers={'User-Agent':'IL7RA-research-MSA/1.0'})
 with op.open(req,timeout=60) as response:return response.read()
try:
 q=''.join((r/'target.fasta').read_text().splitlines()[1:])
 state('submitting')
 f=r/'msa-ticket.json'
 if f.exists():j=json.loads(f.read_text())
 else:
  j=json.loads(request('ticket/msa',urllib.parse.urlencode({'q':'>101\n'+q+'\n','mode':'env'}).encode()))
  f.write_text(json.dumps(j,indent=2))
 if not j.get('id'):raise RuntimeError('No MSA ticket: '+str(j))
 jid=j['id'];state('waiting',ticket=jid)
 start=time.monotonic()
 while j.get('status') in ['UNKNOWN','PENDING','RUNNING'] and time.monotonic()-start<1800:
  time.sleep(10);j=json.loads(request('ticket/'+jid));state('waiting',ticket=jid,server_status=j.get('status'))
 if j.get('status')!='COMPLETE':raise RuntimeError('MSA not complete: '+str(j))
 raw=request('result/download/'+jid);(r/'msa-result.tar.gz').write_bytes(raw)
 seqs=[q];seen={q}
 with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as t:
  for member in t.getmembers():
   if Path(member.name).name not in ['uniref.a3m','bfd.mgnify30.metaeuk30.smag30.a3m']:continue
   content=t.extractfile(member).read().decode().replace('\x00','')
   (r/Path(member.name).name).write_text(content)
   current=''
   for line in content.splitlines()+['>END']:
    if line.startswith('>'):
     if current:
      aligned=re.sub('[a-z.]','',current)
      if len(aligned)==len(q) and sum(c!='-' for c in aligned)>=len(q)*.5 and current not in seen:
       seqs.append(current);seen.add(current)
     current=''
    elif not line.startswith('#'):current+=line.strip()
 seqs=seqs[:1024]
 if len(seqs)<2:raise RuntimeError('No homologs recovered; do not label query-only as MSA.')
 (r/'target.a3m').write_text(''.join('>query\n'+s+'\n' if i==0 else '>homolog_'+str(i)+'\n'+s+'\n' for i,s in enumerate(seqs)))
 state('complete',ticket=jid,rows=len(seqs),query_length=len(q),source='ColabFold MMseqs2 UniRef/environmental search; public target only',minimum_query_coverage=.5)
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise
