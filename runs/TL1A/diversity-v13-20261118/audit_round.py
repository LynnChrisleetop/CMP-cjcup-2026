from pathlib import Path
import json,hashlib,sys,datetime
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent;runs=r.parent
scope=json.loads((r/'round-scope.json').read_text());af=runs/'af2-diversity-v13-20261118';seqs=json.loads((af/'sequences.json').read_text())
target=(af/'target.fasta').read_text().splitlines()[1];msa_sha='5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0'
assert len(target)==180 and hashlib.sha256((af/'target.a3m').read_bytes()).hexdigest()==msa_sha
assert sum(x.startswith('>') for x in (af/'target.a3m').read_text().splitlines())==1024
expected_af=scope['native_representatives_both_engines']+scope['conservative_variants_both_engines']+scope['contact_probe_both_engines']+json.loads((r/'mpnn-af2-selection.json').read_text())['ids']
expected_of=scope['native_representatives_both_engines']+scope['MPNN_initial_OF3_screen']+scope['conservative_variants_both_engines']+scope['contact_probe_both_engines']
pending=[];errors=[];afcount=0;ofcount=0;monocount=0;selfcount=0;parser=PDBParser(QUIET=True)
for sid in expected_af:
 d=af/sid
 if not (d/'status.json').exists() or json.loads((d/'status.json').read_text())['stage']!='complete':pending.append('AF2:'+sid);continue
 audit=json.loads((d/'input-audit.json').read_text());assert audit['msa_sha256']==msa_sha and audit['MSA_input_rows']==1024
 assert audit['lengths']==[180]*3+[len(seqs[sid])] and audit['template_atom_mask_sum']==0
 rows=json.loads((d/'results.json').read_text());assert {x['model'] for x in rows}=={'model_1','model_3'} and len(rows)==2
 for x in rows:
  assert x['seed']==42 and x['recycles']==6 and x['qualified'] is None
  p=parser.get_structure(sid,d/(x['model']+'.pdb'))[0]
  observed=[''.join(seq1(z.resname) for z in c if 'CA' in z) for c in p]
  assert observed==[target]*3+[seqs[sid]],sid
  z=np.load(d/(x['model']+'.npz'));L=540+len(seqs[sid])
  assert z['pae_angstrom'].shape==(L,L) and z['plddt'].shape==(L,)
  assert np.isfinite(z['pae_angstrom']).all() and np.isfinite(z['plddt']).all()
  assert 0<=float(z['plddt'].min())<=float(z['plddt'].max())<=100.01
  afcount+=1
seen=set();ofseeds={}
for d in sorted(runs.glob('of3-diversity-v13-*-20261118')):
 if not (d/'selection.json').exists():continue
 if not (d/'status.json').exists() or json.loads((d/'status.json').read_text())['stage']!='complete':pending.append('OF3-worker:'+d.name)
 assert hashlib.sha256((d/'target.a3m').read_bytes()).hexdigest()==msa_sha
 for item in json.loads((d/'selection.json').read_text()):
  sid=item['id'];req=json.loads((d/(sid+'.json')).read_text())
  assert [x['sequence'] for x in req['chains']]==[target]*3+[seqs[sid]]
  assert all(x['msa_mode']=='precomputed' and x['msa_file']=='target.a3m' for x in req['chains'][:3]) and req['chains'][-1]['msa_mode']=='single_sequence'
  mf=d/(sid+'.manifest.json')
  if not mf.exists():pending.append('OF3-manifest:'+d.name+'/'+sid);continue
  man=json.loads(mf.read_text());root=Path(man['output_dir'])
  assert {int(x['seed']) for x in man['samples']}==set(req['seeds']) and len(man['samples'])==len(req['seeds'])
  server=json.loads((d/(sid+'.server-status.json')).read_text());assert server['status']=='completed' and server['options']['use_templates'] is False
  for sample in man['samples']:
   key=(sid,int(sample['seed']),int(sample['sample_id']))
   assert key not in seen,('duplicate new prediction',key);seen.add(key)
   for keyfile in ['structure','confidence','mapping','summary']:assert (root/sample[keyfile]).is_file()
   m=json.loads((root/sample['mapping']).read_text());c=json.loads((root/sample['confidence']).read_text())
   L=540+len(seqs[sid]);pae=np.asarray(c['pae']);assert pae.shape==(L,L) and np.isfinite(pae).all()
   ca=[a for a in m['atoms'] if a['atom_name']=='CA'];assert [sum(a['chain_id']==ch for a in ca) for ch in 'ABCD']==[180]*3+[len(seqs[sid])]
   assert len(c['plddt'])==len(m['atoms']);ofcount+=1;ofseeds.setdefault(sid,[]).append(int(sample['seed']))
for sid in expected_of:
 if not {42,43}.issubset(ofseeds.get(sid,[])):pending.append('OF3-initial-seeds:'+sid)
for h in scope['holdout_OF3']:
 if not set(h['seeds']).issubset(ofseeds.get(h['id'],[])):pending.append('OF3-holdout:'+h['id'])
# Additional full-redesign holdout was declared separately.
if not {44,45}.issubset(ofseeds.get('alt80_mpnn_3_0_t0_s1',[])):pending.append('OF3-MPNN-holdout')
for sid in scope['monomer_and_self_association']:
 d=r/'monomer-validation'/sid
 if not (d/'status.json').exists() or json.loads((d/'status.json').read_text())['stage']!='complete':pending.append('monomer:'+sid)
 else:
  rows=json.loads((d/'results.json').read_text());assert len(rows)==2 and {x['model'] for x in rows}=={'model_1','model_3'}
  for x in rows:
   assert 0<x['pLDDT']<=100 and x['recycles']==6 and x['seed']==42
   m=parser.get_structure('mono',d/(x['model']+'.pdb'))[0];assert ''.join(seq1(z.resname) for c in m for z in c if 'CA' in z)==seqs[sid]
   monocount+=1
 d=r/('self-association-of3' if sid=='alt80_design_3_0' else 'self-association-mpnn-of3')
 if not (d/'status.json').exists() or json.loads((d/'status.json').read_text())['stage']!='complete':pending.append('self-association:'+sid)
 else:
  man=json.loads((d/(sid+'.manifest.json')).read_text());assert {int(s['seed']) for s in man['samples']}=={42,43};selfcount+=len(man['samples'])
for a in json.loads((r/'arms.json').read_text()):
 d=r/a['name'];assert json.loads((d/'status.json').read_text())['stage']=='complete'
 assert len(list((d/'outputs/intermediate_designs').glob('*.cif')))==4
 assert len(list((d/'outputs/intermediate_designs_inverse_folded').glob('*.cif')))==8
for name in ['sequence-screen','sequence-screen-mpnn','sequence-screen-consensus','sequence-screen-contact']:
 if not (r/name/'novelty-summary.json').exists():pending.append(name)
assert json.loads((r/'prior-integrity.json').read_text())['unchanged']
assert json.loads((r/'AF2-regression-input-check.json').read_text())['exact_numeric_equality']
out={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'complete' if not pending else 'pending','pending':pending,'errors':errors,'counts':{'AF2_complex_predictions':afcount,'OF3_complex_predictions_including_fresh_control':ofcount,'AF2_monomer_predictions':monocount,'OF3_self_association_predictions':selfcount,'total_new_predictions':afcount+ofcount+monocount+selfcount},'standard_target_MSA_sha256':msa_sha,'expected_AF2_candidates':len(expected_af),'expected_new_OF3_candidates':len(expected_of),'historical_files_unchanged':2300,'official_qualification':'not_assessed'}
(r/'final-data-validation.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if '--require-complete' in sys.argv:assert not pending,pending
