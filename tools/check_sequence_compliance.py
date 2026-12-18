#!/usr/bin/env python3
"""Basic minibinder FASTA checks only. Never labels a sequence competition-ready."""
import argparse,hashlib,json,re,sys
from pathlib import Path
def screen(records,minimum=40,maximum=100):
    seen={}; ids=set(); out=[]
    for name,raw in records:
        seq=''.join(raw.split()).upper(); errors=[]; warnings=[]
        if not name or name in ids: errors.append('missing_or_duplicate_record_id')
        ids.add(name)
        if not minimum<=len(seq)<=maximum: errors.append('length_outside_range')
        if set(seq)-set('ACDEFGHIKLMNPQRSTVWY'): errors.append('nonstandard_residues')
        digest=hashlib.sha256(seq.encode()).hexdigest()
        if digest in seen: errors.append('duplicate_sequence:'+seen[digest])
        else: seen[digest]=name
        if re.search(r'N[^P][ST]',seq): warnings.append('N_glycosylation_sequon_not_occupancy')
        if 'C' in seq: warnings.append('cysteine_requires_disulfide_review')
        out.append({'id':name,'length':len(seq),'sequence_sha256':digest,'basic_checks_pass':not errors,'errors':errors,'warnings':warnings,'manual_checks_pending':['signal_peptide_and_tags','novelty','structure_and_binding','official_submission_requirements']})
    return out
def read_fasta(path):
    records=[]; name=None; chunks=[]
    for line in path.read_text().splitlines():
        if not line.strip(): continue
        if line.startswith('>'):
            if name is not None: records.append((name,''.join(chunks)))
            name=line[1:].strip(); chunks=[]
        elif name is None: raise ValueError('Sequence before first FASTA header')
        else: chunks.append(line.strip())
    if name is not None: records.append((name,''.join(chunks)))
    if not records: raise ValueError('Empty FASTA')
    return records
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('fasta',type=Path); p.add_argument('--out',type=Path,required=True); a=p.parse_args()
    r=screen(read_fasta(a.fasta)); a.out.parent.mkdir(parents=True,exist_ok=True); a.out.write_text(json.dumps(r,indent=2)+'\n')
    print('records:',len(r),'basic_pass:',sum(x['basic_checks_pass'] for x in r)); sys.exit(any(not x['basic_checks_pass'] for x in r))
