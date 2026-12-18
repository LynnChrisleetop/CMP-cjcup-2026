from pathlib import Path
import importlib.util
import json
import sys
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, PDBIO
from Bio.SeqUtils import seq1

r=Path(__file__).resolve().parent
ev=r.parents[1]
spec=importlib.util.spec_from_file_location('glycan_check',r/'glycan-check.py')
glycan=importlib.util.module_from_spec(spec)
spec.loader.exec_module(glycan)
policy=json.loads((r/'geometry-policy.json').read_text())
raw=json.loads((r/'whole-binder-audit.json').read_text())
def write(p,obj):p.write_text(json.dumps(obj,indent=2)+'\n')

source=ev/'two-track-dual-glycan-20261126/IL7RA/route-a/conformers/lead62.pdb'
contexts=[]
selected=[]
for item in sorted(raw['successful'],key=lambda x:(-len(x['frames']),x['footprint_J'],-x['geometry']['binder_backbone_burial_A2'])):
    dual=glycan.audit(item['coords'])
    observations=[]
    for row in dual.values():
        n=row['n182_available_conformations'];k=row['n182_compatible_conformations']
        observations.append(row['n151_resolved_min_binder_A']>=2 and k>=3 and k>=.5*n and row['tag_anchor_min_A']>=12)
    item['dual_glycan_pass']=all(observations)
    item['dual_glycan']=dual
    contexts.append(item)
    if not item['dual_glycan_pass']:
        continue
    from geometry import audit
    probe=MMCIFParser(QUIET=True).get_structure(item['id'],item['coords'])
    p=r/f"{item['id']}-exact.pdb"
    io=PDBIO()
    io.set_structure(probe)
    io.save(str(p))
    result=audit(p,'D',dict(target=str(source),design_support=item))
    write(r/f"{item['id']}-exact-geometry.json",result)
    if not result['passed']:
        item['exact_post_generation_gate']=False
        continue
    item['exact_post_generation_gate']=True
    if any(
      len(set(item['footprint'])&set(old['footprint']))/len(set(item['footprint'])|set(old['footprint']))>.2 or
      np.dot(item['orientation_axis'],old['orientation_axis'])>.9 for old in selected):
        continue
    selected.append(item)
    if len(selected)==2:
        break
write(r/'dual-glycan-and-approach-audit.json',dict(probe_count=len(raw['successful']),screened=contexts,selected=[x['id'] for x in selected],note='Observed N151 glycans; N182 model transplants crystallographic chitobiose and tests torsions. It is a conformation sensitivity screen.'))
if not selected:
    (r/'geometry-stop').touch()
    (r/'generation-ready').touch()
    sys.exit(0)
source=ev/'two-track-dual-glycan-20261126/IL7RA/route-a/conformers/lead62.pdb'
obs=PDBParser(QUIET=True).get_structure('full',source)[0]['A']
target=(ev/'two-track-calibration-20261125/bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1]
assert ''.join(seq1(x.resname) for x in obs)==target
for index,item in enumerate(selected):
    work=r/f'route-{index+1}'
    work.mkdir(exist_ok=True)
    ids=[f'A{i-20}' for i in item['patch']['anchors_uniprot']]
    selection=dict(id=f'il7ra_bc_novel{index+1}',target=str(source),chain='A',hotspots=','.join(ids),length=policy['length'],seeds=policy['generation_seeds'][2*index:2*index+2],design_support=item)
    write(work/'plan.json',selection)
write(r/'selection.json',dict(number_of_routes=len(selected),source_pdb=str(source)))
