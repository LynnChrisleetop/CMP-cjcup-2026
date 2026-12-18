#!/usr/bin/env python3
"""Geometric review of existing exploratory hotspots, not binding-site validation."""
import copy,csv,json
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser,ShrakeRupley
ROOT=Path(__file__).resolve().parents[1]
base=ROOT/'targets/TL1A/prepared/2026-11-03/human'
model=PDBParser(QUIET=True).get_structure('TL1A',base/'design_input/2RE9_assembly_ABC.pdb')[0]
sr=ShrakeRupley(n_points=300); sr.compute(model,level='R')
mono=copy.deepcopy(model)
for c in list(mono):
    if c.id!='A': mono.detach_child(c.id)
sr.compute(mono,level='R')
rows=list(csv.DictReader((base/'2RE9_assembly.residue_map.tsv').read_text().splitlines(),delimiter='\t'))
mapping={int(r['auth_seq_id']):r for r in rows if r['auth_chain']=='A' and r['has_coords']=='1'}
others=np.array([a.coord for c in model if c.id!='A' for a in c.get_atoms() if a.element!='H'])
review=json.loads((base/'sequence_review.json').read_text())
sequons=review.get('n_linked_sequons',[])
results=[]
for num in range(35,40):
    res=model['A'][num]; atoms=np.array([a.coord for a in res if a.element!='H'])
    m=mapping[num]; distances=[]
    for q in sequons:
        possible=[int(r['auth_seq_id']) for r in rows if r['auth_chain']=='A' and int(r['target_index'])==q['target_index'] and r['has_coords']=='1']
        if possible:
            site=model['A'][possible[0]]
            distances.append({'uniprot_index':q['uniprot_index'],'motif':q['motif'],'CA_distance_A':round(float(np.linalg.norm(res['CA'].coord-site['CA'].coord)),2)})
    results.append({'hotspot':'A'+str(num),'target_index':int(m['target_index']),'uniprot_index':int(m['uniprot_index']),'residue':res.resname,'sasa_trimer_A2':round(res.sasa,2),'sasa_isolated_chain_A2':round(mono['A'][num].sasa,2),'buried_by_other_chains_A2':round(mono['A'][num].sasa-res.sasa,2),'nearest_other_chain_heavy_atom_A':round(float(np.linalg.norm(atoms[:,None,:]-others[None,:,:],axis=-1).min()),2),'sequon_CA_distances':distances})
out={'method':'Biopython ShrakeRupley, 300 points, default radii/probe; heavy-atom nearest distances','hotspots':results,'limitations':['Geometric exposure does not establish affinity or a functional epitope.','Distances to sequon CA atoms do not establish glycan clearance or occupancy.','Competition experimental construct and glycoform remain unconfirmed.','No coordinates or hotspot choices were changed.']}
(ROOT/'reports/TL1A_hotspot_geometry_2026-11-11.json').write_text(json.dumps(out,indent=2)+'\n')
for r in results: print(r['hotspot'], 'UniProt',r['uniprot_index'],'SASA',r['sasa_trimer_A2'],'burial',r['buried_by_other_chains_A2'],'nearest other chain',r['nearest_other_chain_heavy_atom_A'])
