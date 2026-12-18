import json
from pathlib import Path
import re
import sys

import numpy as np
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rfd3"))
from screen_and_inverse import (buried_area, ca_coordinates, common_atoms, compare_family, fit,
                                heavy, historical_families, known, same_structural_family)

PDB = PDBParser(QUIET=True)
AUDIT = json.loads((HERE.parent / "matched-input-audit.json").read_text())
TARGET = PDB.get_structure("target", AUDIT["target_file"])[0]
HOT = {(key[0], int(key[1:])) for key in AUDIT["hotspots_in_model_numbering"]}


def save(path, val):
    out = HERE / path
    temp = out.with_suffix(".tmp")
    temp.write_text(json.dumps(val, indent=2, allow_nan=False) + "\n")
    temp.replace(out)


def write_pdb(path, obj):
    io = PDBIO()
    io.set_structure(obj)
    io.save(str(path))


def relabel(m):
    lengths = {c.id: len(c) for c in m}
    assert lengths == {"A": 540, "B": 80}, lengths
    before = m.copy()
    for chain in list(before):
        before.detach_child(chain.id)
    residues = list(m["A"])
    for i, ch in enumerate("ABC"):
        chain = Chain(ch)
        for index, res in enumerate(residues[180 * i:180 * (i + 1)], 1):
            r = res.copy()
            assert r.resname == TARGET[ch][index].resname, (ch, index)
            r.id = (" ", index, " ")
            chain.add(r)
        before.add(chain)
    binder = Chain("D")
    for index, res in enumerate(m["B"], 1):
        r = res.copy()
        r.id = (" ", index, " ")
        binder.add(r)
    before.add(binder)
    return before


def overlap(m, scope="heavy"):
    d = heavy(m["D"]) if scope == "heavy" else [a for a in heavy(m["D"]) if a.name in ("N", "CA", "C", "O")]
    assert len(d) >= 320 and all(a in r for r in m["D"] for a in ("N", "CA", "C", "O"))
    contacts, clash = {}, 0
    for ch in "ABC":
        t = heavy(m[ch])
        mat = cdist([a.coord for a in t], [a.coord for a in d])
        pairs = {(t[i].parent.id[1], d[j].parent.id[1]) for i, j in zip(*np.where(mat < 4.5))}
        positions = sorted({i for i, j in pairs})
        clash += int((mat < 1.5).sum())
        contacts[ch] = {
            "contacted_target_residues": positions, "pair_count": len(pairs),
            "detected_hotspots": sorted(i for i in positions if (ch, i) in HOT),
        }
    maximum = max(float(np.linalg.norm(y["N"].coord - x["C"].coord))
                  for x, y in zip(m["D"], list(m["D"])[1:]))
    return {"contact_scope": scope, "contacts_4p5A": contacts, "hard_clashes_lt_1p5A": clash, "max_peptide_CN_A": maximum}


def normalize(row):
    obj = PDB.get_structure(row["id"], row["source"])[0]
    raw = relabel(obj)
    seq = "".join(seq1(r.resname) for r in raw["D"])
    assert seq == row["sequence"], "native sequence altered"
    x = np.concatenate([ca_coordinates(raw[ch])[16:] for ch in "ABC"])
    y = np.concatenate([ca_coordinates(TARGET[ch])[16:] for ch in "ABC"])
    rot, shift, rms = fit(x, y)
    assert rms <= 3, ("target_core_RMSD_A", rms)
    for atom in raw.get_atoms():
        atom.coord = (atom.coord @ rot + shift).astype(np.float32)
    normalized = TARGET.copy()
    binder = raw["D"].copy()
    normalized.add(binder)
    f = HERE / "normalized" / f"{row['id']}.pdb"
    f.parent.mkdir(exist_ok=True)
    write_pdb(f, normalized)
    match0, match1, matched = common_atoms(raw, normalized)
    report = {
        "target_core_RMSD_A": rms,
        "raw_native_geometry": overlap(raw),
        "normalized_native_geometry": overlap(normalized),
        "common_atom_geometry": {
            "atom_counts": matched, "raw": overlap(match0), "normalized": overlap(match1),
            "buried_area_raw_A2": buried_area(match0), "buried_area_normalized_A2": buried_area(match1),
        },
    }
    return normalized, f, report


def matched_gate(report):
    norm = report["normalized_native_geometry"]
    raw = report["raw_native_geometry"]
    reasons = []
    for label, structure in (("raw", raw), ("normalized", norm)):
        if structure["hard_clashes_lt_1p5A"]:
            reasons.append(label + "_hard_clashes")
        if structure["max_peptide_CN_A"] > 1.8:
            reasons.append(label + "_broken_backbone")
        c = structure["contacts_4p5A"]
        if sum(len(t["contacted_target_residues"]) for t in c.values()) < 10:
            reasons.append(label + "_fewer_than_10_target_positions")
        if any(len(c[ch]["contacted_target_residues"]) < 3 or not c[ch]["detected_hotspots"] for ch in "AC"):
            reasons.append(label + "_intended_two_protomer_interface_missing")
    return reasons


def main():
    assert (HERE / "GENERATION_COMPLETE").exists()
    path = HERE / "native-trajectory.json"
    rows = json.loads(path.read_text()) if path.exists() else []
    archive = historical_families()
    provisional, accepted = [], []
    for item in rows:
        row = dict(item)
        row["parent"] = "tl_prospective_fixed_2"
        row["backbone"] = row["id"]
        row["own_design"] = True
        row["geometry_pass"] = False
        row["rejection_reasons"] = []
        row["raw_generator_source"] = row["source"]
        provisional.append(row)
        try:
            normalized, side, report = normalize(row)
        except (ValueError, AssertionError, KeyError) as exc:
            row["rejection_reasons"].append(str(exc))
            continue
        row.update(geometry=report, source=str(side), source_model=str(side),
                   binder_chain="D", target_output_to_canonical=dict(zip("ABC", "ABC")))
        failures = matched_gate(report)
        if item["termination"]:
            failures.append("generator_" + item["termination"])
        row["geometry_pass"] = not failures
        seq = row["sequence"]
        if seq in known:
            failures.append("known_sequence")
        if set(seq) - set("ACDEFGHIKLMNPQRSTVWY") or "C" in seq or re.search(r"N[^P][ST]", seq):
            failures.append("sequence_prefilter")
        coordinates = ca_coordinates(normalized["D"])
        comparisons = {k: compare_family(coordinates, ref) for k, ref in archive.items()}
        row["family_alignments"] = comparisons
        if any(same_structural_family(c) for c in comparisons.values()):
            failures.append("represented_CA_family")
        row["rejection_reasons"] = failures
        if not failures:
            archive[row["id"]] = coordinates
            known.add(seq)
            accepted.append(row)
    panel = sorted(accepted, key=lambda r: (-r["binder_plddt"], r["id"]))
    picked = panel[:2]
    save("ledger-proposals.json", provisional)
    save("geometry.json", [{k: v for k, v in row.items() if k != "sequence"} for row in provisional])
    save("panel.json", panel)
    for filename in ("selected.json", "proposals.json"):
        save(filename, picked)
    print(json.dumps({
        "completed_native_candidates": len(rows),
        "geometry_pass": sum(r["geometry_pass"] for r in provisional),
        "qualified_families": len(accepted),
        "fold_panel": len(panel),
        "provisional_full_complex_cap": len(picked),
    }))


if __name__ == "__main__":
    main()

