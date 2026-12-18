from pathlib import Path
import json,hashlib,datetime
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A'
seqs=json.loads((r/'sequences.json').read_text());old=json.loads((runs/'af2-standard-msa-v11-20261118/sequences.json').read_text())
assert all(old[k]==v and len(v)==80 and set(v)<=set('ACDEFGHIKLMNPQRSTVWY') for k,v in seqs.items())
target=(r/'full-target-msa/target.fasta').read_text().splitlines()[1]
assert len(target)==180
msa=(r/'full-target-msa/target.a3m').read_text();assert msa.splitlines()[1]==target
assert sum(x.startswith('>') for x in msa.splitlines())==1024
parser=PDBParser(QUIET=True);afcount=0
for sid in ['d20_v11_07','d20_v11_06','d20_v10_05']:
 d=runs/'af2-standard-fulltarget-v11-20261118'/sid
 audit=json.loads((d/'input-audit.json').read_text())
 assert audit['lengths']==[180,180,180,80]
 assert audit['MSA_input_rows']==1024 and audit['template_atom_mask_sum']==0
 results=json.loads((d/'results.json').read_text());assert len(results)==2
 for row in results:
  model=parser.get_structure('m',d/(row['model']+'.pdb'))[0]
  extracted=[''.join(seq1(res.resname) for res in ch if 'CA' in res) for ch in model]
  assert extracted==[target,target,target,seqs[sid]],(sid,row['model'])
  x=np.load(d/(row['model']+'.npz'));assert x['pae_angstrom'].shape==(620,620) and x['plddt'].shape==(620,)
  assert np.isfinite(x['pae_angstrom']).all() and np.isfinite(x['plddt']).all()
  afcount+=1
ofcount=0
for mf in (runs/'of3-fulltarget-v11-20261118').glob('*.manifest.json'):
 man=json.loads(mf.read_text());sid=mf.name.replace('.manifest.json','')
 request=json.loads((mf.parent/(sid+'.json')).read_text())
 assert [ch['sequence'] for ch in request['chains']]==[target]*3+[seqs[sid]]
 assert request['seeds']==[42,43] and request['num_samples']==1
 for s in man['samples']:
  root=Path(man['output_dir']);mapping=json.loads((root/s['mapping']).read_text())
  assert [sum(t['chain_id']==ch for t in mapping['tokens']) for ch in 'ABCD']==[180]*3+[80]
  for key in ['structure','confidence','mapping','summary']:assert (root/s[key]).stat().st_size>0
  ofcount+=1
assert afcount==ofcount==6
idx=json.loads((r/'ipsae/source-index.json').read_text());rows=json.loads((r/'ipsae/binder-pair-scores.json').read_text())
assert len(idx)==87 and len(rows)==87*18
for entry in idx:
 d=Path(entry['folder'])
 for cut in [10,15]:
  assert (d/f'model_{cut}_{cut}.txt').stat().st_size>1000
assert json.loads((r/'previous-v11-integrity.json').read_text())['unchanged']
exact=json.loads((r/'novelty/exact73-scan.json').read_text())
assert exact['records_scanned']=={'pdb-proteins.fasta':1120028,'swissprot.fasta':576073,'patent-supplement.fasta':592}
assert exact['hits']==[]
assert json.loads((r/'novelty/self-test/verification.json').read_text())['passed']
assert len(json.loads((r/'monomer-review.json').read_text()))==8
assert len(json.loads((r/'self-association-review.json').read_text())['rows'])==6
assert len(json.loads((r/'full-target-structure-review.json').read_text()))==12
validation={'status':'passed','time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'candidate_and_control_sequences':7,'new_fulltarget_AF2':afcount,'new_fulltarget_OF3':ofcount,'new_monomer_AF2':8,'new_selfassociation_OF3':6,'ipSAE_complex_structures':len(idx),'ipSAE_pair_direction_cutoff_rows':len(rows),'prior_v11_files_unchanged':537,'official_novelty_status':'pending','official_submission':'not_submitted','experimental_developability':'not_measured'}
(r/'final-validation.json').write_text(json.dumps(validation,indent=2))
# Hash stable result/source artifacts, excluding reproducible search caches, reference expansions and executable unpack tree.
files=[]
excluded={'tools','document-backups'}
for f in r.rglob('*'):
 rel=f.relative_to(r)
 if not f.is_file() or f.is_symlink() or any(part in excluded or part.endswith('-tmp') or part=='tmp' or part=='__pycache__' for part in rel.parts):continue
 if f.name in ['SHA256SUMS','checksum-verification.json'] or f.suffix in ['.log','.pid'] or f.name.endswith('.transfer-part'):continue
 if 'novelty' in rel.parts and f.name in ['pdb-proteins.fasta','swissprot.fasta']:continue
 files.append(f)
for folder in [runs/'af2-standard-fulltarget-v11-20261118',runs/'of3-fulltarget-v11-20261118']:
 for f in folder.rglob('*'):
  if f.is_file() and not f.is_symlink() and f.suffix not in ['.log','.pid'] and '__pycache__' not in f.parts:files.append(f)
files.append(p/'docs/TL1A_V11可开发性新颖性与参赛缺口复核_2026-11-18.md')
def digest(f):
 h=hashlib.sha256()
 with f.open('rb') as stream:
  for b in iter(lambda:stream.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
records=[(digest(f),f.relative_to(p).as_posix()) for f in sorted(set(files))]
(r/'SHA256SUMS').write_text(''.join(h+'  '+name+'\n' for h,name in records))
bad=[name for h,name in records if digest(p/name)!=h]
assert not bad
(r/'checksum-verification.json').write_text(json.dumps({'verified_files':len(records),'failures':bad,'base':str(p),'excluded':'MMseqs reproducible tmp caches, unpacked tools, uncompressed reference expansions (compressed source hashes included), document backups, logs, pid files, checksum self-files'},indent=2))
print(json.dumps(validation));print('checksummed and verified',len(records))
