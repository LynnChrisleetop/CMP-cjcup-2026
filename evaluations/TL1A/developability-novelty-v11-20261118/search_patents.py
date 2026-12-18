from pathlib import Path
import re,html,json,subprocess,sys
r=Path(__file__).resolve().parent;n=r/'novelty';n.mkdir(exist_ok=True)
records=[]
for f in (r/'sources').glob('patent*.html'):
 patent=f.stem.replace('patent-','')
 for ti,table in enumerate(re.findall(r'<table\b[^>]*>(.*?)</table>',f.read_text(),re.S)):
  active={};label=None
  def finish(col):
   item=active.pop(col,None)
   if item and len(item['sequence'])>=40:records.append(item)
  for ri,tr in enumerate(re.findall(r'<tr\b[^>]*>(.*?)</tr>',table,re.S)):
   cells=[re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>',' ',x))).strip() for x in re.findall(r'<t[dh]\b[^>]*>(.*?)</t[dh]>',tr,re.S)]
   for ci,c in enumerate(cells):
    match=re.search(r'SEQ\s*ID\s*NO[:.\s]*(\d+)',c,re.I)
    if match:
     for col in list(active):finish(col)
     label=match.group(1)
    seq=re.sub(r'\s+','',c)
    if (len(seq)>=4 or (ci in active and len(seq)>=1)) and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',seq):
     newlabel=cells[ci-1] if ci and re.fullmatch(r'\d+',cells[ci-1]) else (label if len(cells)==1 else None)
     if newlabel is not None and (ci not in active or active[ci]['label']!=newlabel):finish(ci)
     if ci not in active:active[ci]={'patent':patent,'table_index':ti,'column_index':ci,'start_row':ri,'label':newlabel,'sequence':'','chunks':[]}
     active[ci]['sequence']+=seq;active[ci]['chunks'].append({'row':ri,'text':c})
    elif c and ci in active:finish(ci)
  for col in list(active):finish(col)
# Preserve all extraction provenance; deduplicate exact sequences only for search.
(n/'patent-table-extraction.json').write_text(json.dumps(records,indent=2))
seen={};lines=[]
for i,x in enumerate(records):
 if x['sequence'] in seen:continue
 sid=f"{x['patent']}_table{x['table_index']}_col{x['column_index']}_row{x['start_row']}_label{x['label']}"
 seen[x['sequence']]=sid;lines.append('>'+sid+'\n'+x['sequence']+'\n')
(n/'patent-supplement.fasta').write_text(''.join(lines))
(n/'patent-scope.json').write_text(json.dumps({'records':len(records),'unique_sequences':len(seen),'scope':'Sequences extracted by table/column continuation from two public TL1A-binding patent HTML records. Includes antibody chains, targets and table fragments; not an exhaustive validated-positive TL1A minibinder reference set, and not the promotional 84-VH dataset.','minimum_length':40,'limitations':'Table labels are contextual and not independently verified ST.26 SEQ IDs. All original chunks retained. No official novelty PASS is inferred.'},indent=2))
cmd=[str(r/'tools/mmseqs/bin/mmseqs'),'easy-search',str(r/'candidates-and-controls.fasta'),str(n/'patent-supplement.fasta'),str(n/'patent-hits.tsv'),str(n/'patent-tmp'),'--threads','4','-s','7.5','--max-seqs','10000','--mask','0','--comp-bias-corr','0','-e','100','--format-output','query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qaln,taln']
with (n/'patent-search.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
print('PATENT COMPLETE',len(records),len(seen),flush=True)
