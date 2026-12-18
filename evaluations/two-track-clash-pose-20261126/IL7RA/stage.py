from pathlib import Path
import json, hashlib
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent
ev=r.parents[1]
old=ev/'two-track-surface-direction-20261126/IL7RA'
af=ev/'competition-expansion-followup-20261122/IL7RA/af2'
def hashfile(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
entries=[]
for arm in ('fixed-tangent','fixed-new-footprint'):
    panel=json.loads((old/arm/'panel.json').read_text())
    item=next(x for x in panel if x.get('own_design'))
    item['blind_esm']=str(old/arm/'inference/seed75'/item['id'])
    entries.append(item)
control='il7_long_design_7_1'
control_seq=json.loads((af/'sequences.json').read_text())[control]
control_native=ev/'two-track-calibration-20261125/IL7RA-surface/inference/seed62'/control/'model.pdb'
if not control_native.exists():
    raise FileNotFoundError(control_native)
entries.insert(0,dict(id=control,sequence=control_seq,source=str(control_native),binder_chain='D',alignment_core_uniprot=entries[0]['alignment_core_uniprot'],blind_esm=str(old/'fixed-tangent/inference/seed75'/control)))
target=(af/'target.fasta').read_text().splitlines()[1].strip()
for item in entries:
    source=Path(item['source'])
    model=(MMCIFParser(QUIET=True) if source.suffix=='.cif' else PDBParser(QUIET=True)).get_structure('input',source)[0]
    assert ''.join(seq1(x.resname) for x in model['A'] if 'CA' in x)==target
    assert ''.join(seq1(x.resname) for x in model[item['binder_chain']] if 'CA' in x)==item['sequence']
    item['source_sha256']=hashfile(source)
    item['blind_esm_PAE_sha256']=hashfile(Path(item['blind_esm'])/'confidence-native.npz')
config=dict(seed=78,recycles=6,checkpoint='model_1_multimer_v3',num_ensemble=1,model_type='alphafold2_multimer_v3',code_version='ColabFold 1.5.5, alphafold-colabfold 2.3.6',vendor_model_sha256=hashfile(af/'vendor/alphafold/model/model.py'),target_msa_sha256=hashfile(af/'target.a3m'),target_msa_rows=535,target_length=219,binder_msa='query only',templates=False,initial_guess_position_only=True,msa_max_seq=508,msa_max_extra_seq=2048,bfloat16=True,dropout=False,conditions=['blind','initial_guess'],target_fasta=str(af/'target.fasta'),target_msa=str(af/'target.a3m'),vendor=str(af/'vendor'),weights=str(af/'weights'),candidates=entries)
config['missing_non_gly_CB']='Constructed from N, CA, C with fixed virtual C-beta geometry; native recycle consumes only pseudo-beta distance'
(r/'pair-config.json').write_text(json.dumps(config,indent=2)+'\n')
