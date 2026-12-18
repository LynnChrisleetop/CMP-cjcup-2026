from hashlib import sha256
import itertools
import json
from pathlib import Path
import re

from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1
import numpy as np
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
EVAL = HERE.parents[1]
PRIOR = EVAL / "two-track-motif-epitope-20261125"
CONFIRMED = EVAL / "tl1a-rfd4-confirmed-face-20261125"
PDB = PDBParser(QUIET=True)
CIF = MMCIFParser(QUIET=True)
BACKBONE = {"N", "CA", "C", "O"}
TARGET_OFFSET = 71


def read(path):
    return json.loads(path.read_text())


def output(evidence, name):
    out = HERE / name
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n")
    tmp.replace(out)


def file_ref(p):
    return {"path": str(p), "sha256": sha256(p.read_bytes()).hexdigest()}


def atoms(chain):
    return [a for a in chain.get_atoms() if a.element not in ("H", "D")]


def kabsch(a, b):
    x, y = a.mean(0), b.mean(0)
    u, _, v = np.linalg.svd((a - x).T @ (b - y))
    r = u @ np.diag([1, 1, np.linalg.det(u @ v)]) @ v
    t = y - x @ r
    return r, t, float(np.sqrt(np.mean(np.sum((a @ r + t - b) ** 2, axis=1))))


def curve(c):
    return np.array([r["CA"].coord for r in c])


def atom_ref(a):
    r = a.parent
    return dict(chain=r.parent.id, local=r.id[1], residue=r.resname, atom=a.name,
                occupancy=a.occupancy, alt_loc=a.altloc, bf=a.bfactor,
                coordinate=[float(v) for v in a.coord])


def archived_a53n():
    native = {
        "history": PRIOR / "TL1A/A/inference/seed66",
        "paper": PRIOR / "sensitivity/inference/seed66",
    }
    source = Path(read(HERE / "matched-input-audit.json")["source_paths"][0])
    anchor = PDB.get_structure("fixed_2_seed62", source)[0]
    out = []
    for profile, folder in native.items():
        for label in ["tl_prospective_fixed_2", "tl_fixed2_next_a53n"]:
            p = folder / label
            pdb_path, cif_path = p / "model.pdb", p / "model.cif"
            m = PDB.get_structure(profile, pdb_path)[0]
            mm = CIF.get_structure(profile, cif_path)[0]
            assert {c: len(m[c]) for c in "ABCD"} == {"A": 180, "B": 180, "C": 180, "D": 80}
            physical_fit = []
            ref = {c: curve(anchor[c]) for c in "ABCD"}
            for perm in itertools.permutations("ABC"):
                a = np.concatenate([curve(m[c])[16:] for c in "ABC"])
                b = np.concatenate([ref[c][16:] for c in perm])
                r, t, rms = kabsch(a, b)
                if rms <= 3:
                    brms = float(np.sqrt(np.mean(np.sum((curve(m["D"]) @ r + t - ref["D"]) ** 2, axis=1))))
                    physical_fit.append((brms, rms, "".join(perm)))
            assert physical_fit
            brms, rms, equivalent = min(physical_fit)
            target_map = dict(zip("ABC", equivalent))
            b = atoms(m["D"])
            targets = [a for c in "ABC" for a in atoms(m[c])]
            d = cdist([a.coord for a in b], [a.coord for a in targets])
            serious = []
            for i, j in zip(*np.where(d < 1.5)):
                x, y = b[i], targets[j]
                ax, ay = atom_ref(x), atom_ref(y)
                mx, my = mm[ax["chain"]][ax["local"]][ax["atom"]], mm[ay["chain"]][ay["local"]][ay["atom"]]
                assert np.linalg.norm(mx.coord - x.coord) <= .002 and np.linalg.norm(my.coord - y.coord) <= .002
                serious.append(dict(distance_A=d[i, j], binder=ax, target={**ay,
                                     "source_mapped_chain": target_map[ay["chain"]],
                                     "UniProt_position": ay["local"] + TARGET_OFFSET},
                                    mmCIF_confirmed_distance_A=float(np.linalg.norm(mx.coord - my.coord))))
            native_atom = m["D"][31]["NH1"]
            dists = [dict(raw_chain=c, mapped_chain=target_map[c],
                          distance_A=float(np.linalg.norm(native_atom.coord - m[c][117]["OH"].coord)))
                     for c in "ABC"]
            out.append(dict(profile=profile, id=label, seed=66, sources=[file_ref(pdb_path), file_ref(cif_path)],
                            fit_core_RMSD_A=rms, fit_binder_RMSD_A=brms,
                            target_chain_map=target_map, has_hard_overlap=bool(serious),
                            atom_pairs_lt_1p5A=serious, D31_NH1_to_Tyr117_OH_distance_by_protomer=dists))
    return {"reference_model": file_ref(source), "numbering": "Assay-local Tyr117 is O95150 Tyr188. D31 binder-local.", "results": out}


def geometry(model, labels, crop, scope):
    b = atoms(model["D"])
    if scope == "binder_backbone":
        b = [a for a in b if a.name in BACKBONE]
    target_atoms = {}
    for ch, mapped in zip("ABC", labels):
        target_atoms[mapped] = [a for a in atoms(model[ch]) if crop or a.parent.id[1] >= 17]
    contacts, clashes = set(), 0
    for chain, tar in target_atoms.items():
        d = cdist([a.coord for a in tar], [a.coord for a in b])
        offset = 16 if crop else 0
        contacts.update((chain, tar[i].parent.id[1] + offset, b[j].parent.id[1])
                        for i, j in zip(*np.where(d <= 5.0)))
        clashes += int(np.count_nonzero(d < 1.5))
    return contacts, clashes


def metrics(pairs, clashes, patch):
    hits = {(c, j) for c, j, k in pairs}
    return {
        "target_contacts_total": len(hits),
        "target_positions_by_chain": {c: sorted(j for l, j in hits if c == l) for c in "ABC"},
        "residue_pair_count": len(pairs),
        "target_on_patch_UniProt": sorted({i + 71 for _, i in hits} & patch),
        "hard_atoms_lt_1p5A": clashes,
    }


def archived_rfd4():
    seen = read(CONFIRMED / "rfd4_arm/generated.json")
    maps = read(CONFIRMED / "rfd4_arm/px-sample-audit.json")
    patch = set(read(CONFIRMED / "protocol.json")["target_patches"]["altpatch"]["uniprot"])
    raw = sorted((CONFIRMED / "rfd4-design/inference_samples").rglob("*_generated.cif"))
    assert len(raw) == len(seen) == len(maps) == 4
    rows = []
    for file, official, provenance in zip(raw, seen, maps):
        source = Path(provenance["source"])
        final = Path(official["source"])
        m0, m1, m2 = [CIF.get_structure(p.stem, p)[0] for p in (file, source, final)]
        sequences = ["".join(seq1(r.resname) for r in m["D"]) for m in (m0, m1, m2)]
        assert len(set(sequences)) == 1 and sequences[0] == official["sequence"]
        assert [len(m0[ch]) for ch in "ABC"] == [164] * 3
        assert [len(m2[ch]) for ch in "ABC"] == [180] * 3
        for m in (m0, m1):
            assert max(np.abs(curve(m[ch]) - curve(m0[ch])).max() for ch in "ABCD") < .001
        order = provenance["target_chain_permutation"]
        q0, c0 = geometry(m0, order, True, "binder_backbone")
        q1, c1 = geometry(m2, "ABC", False, "binder_backbone")
        raw_native, severe = geometry(m0, order, True, "native_atoms")
        s = sequences[0]
        r = dict(id=official["id"], source_files=[file_ref(file), file_ref(source), file_ref(final)],
                 target_mapping_raw_to_archived=order,
                 native_sequence_sha256=sha256(s.encode()).hexdigest(), identical_native_sequence_verified=True,
                 preexisting_gate_reported_pass=official["geometry_pass"],
                 preexisting_gate_CN_A=official["max_peptide_CN_A"],
                 native_sequence_cysteines=s.count("C"),
                 native_sequence_NXS_or_NXT=[i.start() + 1 for i in re.finditer(r"N[^P][ST]", s)],
                 raw_geometry_common=metrics(q0, c0, patch), normalized_geometry_common=metrics(q1, c1, patch),
                 matched_scope_contact_Jaccard=len(q0 & q1) / max(len(q0 | q1), 1),
                 raw_geometry_native=metrics(raw_native, severe, patch))
        assert official["patch_contacts"] == len(r["normalized_geometry_common"]["target_on_patch_UniProt"])
        r["geometry_only_pass_on_historical_threshold"] = (
            len(r["normalized_geometry_common"]["target_on_patch_UniProt"]) >= 1
            and r["normalized_geometry_common"]["target_contacts_total"] >= 10
            and c1 == 0 and official["continuous_backbone"] and official["binder_RMSD_to_parent_A"] >= 2
        )
        rows.append(r)
    ses = CONFIRMED / "native-sequon-check"
    e = read(ses / "state.json")
    return {
        "common_comparison": "Target crop 17–180 matched by archived chain map; target-heavy to binder backbone atoms, 5 A contact threshold.",
        "samples": rows,
        "diagnostic_exception": {"decision": e["decision"], "monomer": e["fold"], "pose": e["design_pose"],
                                 "confirmation": [file_ref(ses / f) for f in ("state.json", "paired-evaluations.tsv", "interface-diagnosis.json")]},
    }


def main():
    a = archived_a53n()
    b = archived_rfd4()
    output(a, "a53n-paper-collision-audit.json")
    output(b, "rfd4-native-archive-audit.json")
    for r in a["results"]:
        print("A53N audit:", r["profile"], r["id"],
              [(x["distance_A"], x["binder"]["atom"], x["target"]["chain"]) for x in r["atom_pairs_lt_1p5A"]])
    for r in b["samples"]:
        keys = ["id", "native_sequence_cysteines", "native_sequence_NXS_or_NXT", "geometry_only_pass_on_historical_threshold"]
        print("RFD4 audit:", [r[k] for k in keys],
              r["raw_geometry_common"]["target_contacts_total"],
              r["normalized_geometry_common"]["target_contacts_total"],
              r["raw_geometry_native"]["target_contacts_total"])


if __name__ == "__main__":
    main()

