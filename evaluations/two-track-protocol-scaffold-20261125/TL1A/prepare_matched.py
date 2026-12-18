import hashlib
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
BATCH = HERE.parent
EVALUATIONS = BATCH.parent
PRIOR = EVALUATIONS / "two-track-motif-epitope-20261125" / "TL1A" / "B"
PDB = PDBParser(QUIET=True)
SEGMENTS = (tuple(range(22, 27)), tuple(range(53, 62)))
PRIMARY_HOTSPOTS = {"A51": "CB", "A56": "CB", "A168": "OG1", "A170": "CD"}
SECONDARY_HOTSPOTS = {"C112": "CB", "C117": "OH", "C148": "OG"}
HOTSPOTS = {**PRIMARY_HOTSPOTS, **SECONDARY_HOTSPOTS}


def pick(path, structure, binder_positions):
    class Selected(Select):
        def accept_residue(self, residue):
            label = residue.parent.id
            return residue.id[0] == " " and (label in "ABC" or
                                            (label == "D" and residue.id[1] in binder_positions))

        def accept_atom(self, atom):
            return atom.element not in ("H", "D")

    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(path), Selected())


def heavy(entity):
    return [a for a in entity.get_atoms() if a.element not in ("H", "D")]


def recurring_contacts(model, mapping):
    binder = heavy(model["D"])
    pairs = set()
    for original, canonical in zip("ABC", mapping):
        target = heavy(model[original])
        dist = cdist([a.coord for a in target], [a.coord for a in binder])
        pairs.update((canonical, target[i].parent.id[1], binder[j].parent.id[1])
                     for i, j in zip(*np.where(dist < 4.5)))
    return pairs


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, rows):
    path.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")


def main():
    a = json.loads((PRIOR / "motif-audit.json").read_text())
    sources = [Path(p) for p in a["source_paths"]]
    source, other = [PDB.get_structure(str(i), p)[0] for i, p in enumerate(sources)]
    refs = recurring_contacts(source, "ABC") & recurring_contacts(other, a["chain_equivalence_seed61_to_seed62"])
    fragments = [tuple(sorted((c, i, j) for c, i, j in refs if j in seg)) for seg in SEGMENTS]
    assert [len(q) for q in fragments] == [17, 23]
    for position, atom in HOTSPOTS.items():
        ch, i = position[0], int(position[1:])
        assert atom in source[ch][i] and any(r == i and c == ch for q in fragments for c, r, j in q), position

    for d in ("rfd3", "bindcraft"):
        (HERE / d).mkdir(exist_ok=True)
    common_target = HERE / "target-ABC.pdb"
    motif_input = HERE / "rfd3" / "target-and-motifs.pdb"
    pick(common_target, source, ())
    positions = tuple(j for seg in SEGMENTS for j in seg)
    pick(motif_input, source, positions)
    target = PDB.get_structure("target", common_target)[0]
    motif = PDB.get_structure("motif", motif_input)[0]
    assert [len(target[c]) for c in "ABC"] == [180] * 3
    assert [r.id[1] for r in motif["D"]] == list(positions)
    assert all(a.coord.tolist() == motif[c][a.parent.id][a.id].coord.tolist()
               for c in "ABC" for a in target[c].get_atoms())
    seq = "".join(seq1(source["D"][j].resname) for j in positions)
    design = {}
    output_indices = {}
    for i, (n, g) in enumerate(((15, 25), (20, 26), (23, 23), (24, 29)), 1):
        cterm = 80 - n - g - len(positions)
        tag = f"dual_{i}"
        spec = f"{n}-{n},D22-26,{g}-{g},D53-61,{cterm}-{cterm},/0,A1-180,/0,B1-180,/0,C1-180"
        design[tag] = dict(input=str(motif_input), contig=spec, select_fixed_atoms=True,
                           select_hotspots=HOTSPOTS, infer_ori_strategy="hotspots")
        output_indices[tag] = list(range(n + 1, n + 6)) + list(range(n + 6 + g, n + 15 + g))
    save(HERE / "rfd3/design.json", design)
    audit = {
        "target_file": str(common_target), "target_sha256": sha(common_target),
        "target_protomers": ["A", "B", "C"], "target_lengths": [180] * 3,
        "canonical_site_offset": 71, "hotspots_in_model_numbering": HOTSPOTS,
        "paired_source_seed": a["source_seeds"], "source_paths": a["source_paths"],
        "source_model_sha256": [sha(p) for p in sources],
        "source_chain_equivalence": a["chain_equivalence_seed61_to_seed62"],
        "source_motif_positions": positions, "source_motif_sequence": seq,
        "source_motif_segments": SEGMENTS,
        "paired_source_contacts": sorted(set(x for q in fragments for x in q)),
        "paired_contacts_by_source_segment": fragments,
        "binder_motif_positions_in_products": output_indices,
        "bindcraft_condition": "same fixed_2 contact face as RFD3, freely co-designed 80 aa binder",
        "budget": {"gpu_command_timeout_seconds_each": 1800, "max_prototypes_each": 4,
                   "max_full_complex_families_each": 2},
        "local_screen_and_holdouts": [69, 70, 71],
    }
    save(HERE / "matched-input-audit.json", audit)
    print("Full target mapped A/B/C: 180 each. Independent binder lengths: 80. Source contacts: 17+23.")
    print("Configured 4 fixed dual-fragment RFD3 experiments and 7 shared epitope hotspots.")


if __name__ == "__main__":
    main()

