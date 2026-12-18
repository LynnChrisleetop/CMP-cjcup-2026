from pathlib import Path
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import json

work = Path(__file__).resolve().parent / 'property-pair'
parser = PDBParser(QUIET=True)
audit = {}
for path in sorted((work / 'inference' / 'seed75').glob('*/model.pdb')):
    model = parser.get_structure(path.parent.name, path)[0]
    binder = [atom for atom in model['D'].get_atoms() if atom.element != 'H']
    entries = []
    for chain in model:
        if chain.id == 'D':
            continue
        target = [atom for atom in chain.get_atoms() if atom.element != 'H']
        distances = cdist([atom.coord for atom in binder], [atom.coord for atom in target])
        for i, j in zip(*(distances < 1.5).nonzero()):
            b, t = binder[i], target[j]
            entries.append(dict(distance_A=float(distances[i, j]),
                                binder=[b.parent.id[1], b.parent.resname, b.name],
                                target=[chain.id, t.parent.id[1], t.parent.resname, t.name],
                                target_construct_uniprot_position=t.parent.id[1] + 71))
    audit[path.parent.name] = entries
(work / 'seed75-overlap-audit.json').write_text(json.dumps(audit, indent=2) + '\n')
