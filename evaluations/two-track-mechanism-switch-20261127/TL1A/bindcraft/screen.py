from pathlib import Path
import hashlib,json,re,sys

work=Path(__file__).resolve().parent
eval_root=work.parents[2]
project=eval_root.parent
legacy=eval_root/'two-track-protocol-scaffold-20261125/TL1A/bindcraft'
sys.path.insert(0,str(legacy))
import screen_native as s
s.HERE=work

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

config=json.loads((work/'plan.json').read_text())
trajectories=json.loads((work/'native-trajectory.json').read_text())
assert len(trajectories)==1
expected=config['asym_id'],config['entity_id'],config['sym_id']
row=trajectories[0]
actual=json.loads((work/'raw'/f"{row['id']}.features.json").read_text())
assert (actual['network_asym_id'],actual['network_entity_id'],actual['network_sym_id'])==expected
assert actual['target_length_by_source_chain']==[180,180,180]
source=Path(row['source'])
assert sha(source)==row['source_sha256']
current={'id':row['id'],'sequence':row['sequence'],'native_plddt':row['binder_plddt'],
         'raw_artifact':str(source.relative_to(project)),'raw_sha256':sha(source)}
refs=s.historical_families()
old=eval_root/'two-track-clash-pose-20261126/TL1A/inference/seed78/tl_dualmotif69_2_variant1_tail72/model.pdb'
refs['tail72']=s.ca_coordinates(s.PDB.get_structure('ref',old)[0]['D'])
try:
    model,file,details=s.normalize(row)
    reject=s.matched_gate(details)
    comparisons={k:s.compare_family(s.ca_coordinates(model['D']),v) for k,v in refs.items()}
    current.update(source=str(file.relative_to(project)),design_reference_sha256=sha(file),
                   geometry=details,binder_chain='D',family_alignments=comparisons)
    if any(s.same_structural_family(q) for q in comparisons.values()):reject.append('existing_backbone_family')
except (AssertionError,KeyError,ValueError) as error:
    reject=['invalid_raw_or_mapped_geometry']
    current['error']=str(error)
if row['termination']:reject.append('native_'+row['termination'])
if row['sequence'] in s.known:reject.append('duplicate_sequence')
if not re.fullmatch(r'[ADEF GHIKLMNPQRSTVWY]{80}'.replace(' ',''),row['sequence']) or re.search(r'N[^P][ST]',row['sequence']):
    reject.append('sequence_prefilter')
current['rejections']=reject
current['geometry_pass']=not reject
current['sequence_sha256']=hashlib.sha256(row['sequence'].encode()).hexdigest()
selected=[current] if not reject else []
s.save('geometry-audit.json',[current])
s.save('selected.json',selected)
s.save('stage-counts.json',dict(native_completed=1,geometry_pass=len(selected),selected=len(selected),intermediate_not_nominated=True))
print('geometry result:',not reject, reject)
