from pathlib import Path
import json,hashlib,datetime
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A'
seqs=json.loads((r/'sequences.json').read_text());controls=json.loads((r/'controls.json').read_text())
prior=p/'evaluations/TL1A/developability-novelty-v11-20261118'
assert controls==json.loads((prior/'sequences.json').read_text())
assert all(seqs[k]==v for k,v in controls.items())
selection=json.loads((r/'selection.json').read_text());assert len(selection)==7
for item in selection:
 parent=seqs[item['parent']];s=item['sequence']
 assert len(s)==80 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
 changes=[i+1 for i,(a,b) in enumerate(zip(parent,s)) if a!=b]
 assert 1<=len(changes)<=2 and all(i in [3,6,7,10,14,17,20,21,31,35,38,41,45] for i in changes)
 assert s[51:]==parent[51:] and s[22:29]==parent[22:29]
af=runs/'af2-interface-consensus-v12-20261118';target=(af/'target.fasta').read_text().splitlines()[1];assert len(target)==180
msa=(af/'target.a3m').read_bytes()
assert hashlib.sha256(msa).hexdigest()==hashlib.sha256((prior/'full-target-msa/target.a3m').read_bytes()).hexdigest()
parser=PDBParser(QUIET=True);afcount=0
for sid in ['d20_v12_01','d20_v12_02','d20_v12_05','d20_v12_06','d20_v12_07']:
 d=af/sid;assert json.loads((d/'status.json').read_text())['stage']=='complete'
 audit=json.loads((d/'input-audit.json').read_text());assert audit['lengths']==[180,180,180,80] and audit['MSA_input_rows']==1024 and audit['template_atom_mask_sum']==0
 rr=json.loads((d/'results.json').read_text());assert len(rr)==2
 for x in rr:
  m=parser.get_structure('s',d/(x['model']+'.pdb'))[0]
  aa=[''.join(seq1(res.resname) for res in ch if 'CA' in res) for ch in m]
  assert aa==[target]*3+[seqs[sid]]
  a=np.load(d/(x['model']+'.npz'));assert a['pae_angstrom'].shape==(620,620) and np.isfinite(a['pae_angstrom']).all()
  afcount+=1
ofcount=0
ofdirs=[runs/n for n in ['of3-interface-consensus-v12-20261118','of3-interface-consensus-v12-transfer-20261118','of3-interface-consensus-v12-confirm-20261118']]
for root in ofdirs:
 assert json.loads((root/'status.json').read_text())['stage']=='complete'
 assert (root/'target.a3m').read_bytes()==msa
 for mf in root.glob('*.manifest.json'):
  sid=mf.name.replace('.manifest.json','');request=json.loads((root/(sid+'.json')).read_text())
  assert [c['sequence'] for c in request['chains']]==[target]*3+[seqs[sid]]
  assert all(c['msa_mode']=='precomputed' for c in request['chains'][:3]) and request['chains'][-1]['msa_mode']=='single_sequence'
  man=json.loads(mf.read_text())
  for sample in man['samples']:
   mapping=json.loads((Path(man['output_dir'])/sample['mapping']).read_text())
   assert [sum(t['chain_id']==ch for t in mapping['tokens']) for ch in 'ABCD']==[180]*3+[80]
   observed=[''.join(seq1(x['residue_name']) for x in mapping['residues'] if x['chain_id']==ch) for ch in 'ABCD']
   assert observed==[target]*3+[seqs[sid]]
   ofcount+=1
monocount=0
for sid in ['d20_v12_02','d20_v12_07']:
 d=r/'monomer-validation'/sid;assert json.loads((d/'status.json').read_text())['stage']=='complete'
 for x in json.loads((d/'results.json').read_text()):
  m=parser.get_structure('m',d/(x['model']+'.pdb'))[0]
  aa=[''.join(seq1(res.resname) for res in ch if 'CA' in res) for ch in m]
  assert aa==[seqs[sid]];monocount+=1
 refined=json.loads((r/'representatives'/sid/'sidechain-refinement.json').read_text())
 assert refined['sequence_unchanged'] and refined['max_CA_displacement_A']<1e-4 and refined['after']['pairs_under1_5A']==0
d=r/'self-association-of3';assert json.loads((d/'status.json').read_text())['stage']=='complete'
dimercount=0
for mf in d.glob('*.manifest.json'):
 sid=mf.name.replace('.manifest.json','');req=json.loads((d/(sid+'.json')).read_text())
 assert [x['sequence'] for x in req['chains']]==[seqs[sid]]*2
 for x in req['chains']:assert x['msa_mode']=='single_sequence'
 man=json.loads(mf.read_text());dimercount+=len(man['samples'])
 for sample in man['samples']:
  mapping=json.loads((Path(man['output_dir'])/sample['mapping']).read_text());assert len(mapping['tokens'])==160
  assert [''.join(seq1(x['residue_name']) for x in mapping['residues'] if x['chain_id']==ch) for ch in 'AB']==[seqs[sid]]*2
assert (afcount,ofcount,monocount,dimercount)==(10,22,4,4)
index=json.loads((r/'ipsae/source-index.json').read_text());score=json.loads((r/'ipsae/binder-pair-scores.json').read_text())
assert len(index)==44 and len(score)==44*18
assert all(np.isfinite(x['ipSAE']) and 0<=x['ipSAE']<=1 for x in score)
assert len(json.loads((r/'structure-and-interface-review.json').read_text()))==44
assert len(json.loads((r/'sequence-screen/novelty-summary.json').read_text())['rows'])==7
assert json.loads((r/'prior-integrity.json').read_text())['unchanged']
gates=json.loads((r/'gate-checks.json').read_text())
short=json.loads((r/'next-round-shortlist.json').read_text())
for sid in [short['priority'],short['backup']]:
 if sid.startswith('d20_v12'):assert next(x for x in gates if x['id']==sid)['internal_computational_gates_passed']
validation={'stage':'complete','validation':'passed','time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'new_variants':7,'predictions':{'complex_AF2':afcount,'complex_OF3':ofcount,'monomer_AF2':monocount,'selfassociation_OF3':dimercount},'new_predictions_total':40,'ipSAE_scored_complexes':44,'ipSAE_direction_cutoff_rows':len(score),'old_archives_unchanged':[537,986],'priority':short['priority'],'backup':short['backup'],'official_qualification':'pending','experimental_binding':'not_measured'}
(r/'final-validation.json').write_text(json.dumps(validation,indent=2))
files=[]
for folder in [r,af,*ofdirs]:
 for f in folder.rglob('*'):
  if not f.is_file() or f.is_symlink():continue
  rel=f.relative_to(folder)
  if any(x.endswith('-tmp') or x in ['tmp','__pycache__','document-backups'] for x in rel.parts):continue
  if f.suffix in ['.log','.pid'] or f.name.endswith('.pid.txt') or f.name in ['SHA256SUMS','checksum-verification.json','status.json']:continue
  files.append(f)
files.append(p/'docs/TL1A_V12界面共识迭代与R45K复核_2026-11-18.md')
def digest(f):
 h=hashlib.sha256()
 with f.open('rb') as stream:
  for b in iter(lambda:stream.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
files.extend(f for f in (p/'selections/TL1A/v12-20261118').iterdir() if f.is_file())
records=[(digest(f),f.relative_to(p).as_posix()) for f in sorted(set(files))]
(r/'SHA256SUMS').write_text(''.join(h+'  '+name+'\n' for h,name in records))
bad=[name for h,name in records if digest(p/name)!=h];assert not bad
(r/'checksum-verification.json').write_text(json.dumps({'verified_files':len(records),'failures':bad,'base':str(p),'excluded':'derived search tmp caches, symlinks, logs, process/status files, document backups and checksum self-files'},indent=2))
(r/'status.json').write_text(json.dumps(validation,indent=2))
print(json.dumps(validation));print('files verified',len(records))
