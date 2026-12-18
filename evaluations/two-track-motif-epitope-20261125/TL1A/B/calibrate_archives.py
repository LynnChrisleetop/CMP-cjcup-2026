from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
EVAL = HERE.parents[2]
ARCHIVE = EVAL / "two-track-calibration-20261125"
BOLTZ = ARCHIVE / "independent" / "TL1A"
SECONDARY = ARCHIVE / "tl1a-two-subunit" / "TL1A"
PX = EVAL / "tl1a-pxdesign-20261123" / "px_independent"
CIF = MMCIFParser(QUIET=True)


def read(path):
    return json.loads(path.read_text())


def reference(path):
    return {"source": str(path.relative_to(EVAL)), "sha256": sha256(path.read_bytes()).hexdigest()}


def second_target(path, positions):
    m = CIF.get_structure("boltzgen_raw", path)[0]
    assert [c.id for c in m] == list("ABCD"), path
    assert [len(m[c]) for c in "BCD"] == [164] * 3
    assert 76 <= len(m["A"]) <= 88, path
    backbone = {"N", "CA", "C", "O"}
    binder = np.array([a.coord for a in m["A"].get_atoms() if a.name in backbone])
    neighbor = list(m["C"])
    backbone_distance = [float(cdist(binder, [a.coord for a in r if a.name in backbone]).min())
                         for r in neighbor]
    return {
        **reference(path),
        "canonical_target_chain": "B",
        "output_target_chain": "C",
        "min_binder_backbone_to_target_backbone_A": {str(p + 16): backbone_distance[p - 1]
                                                     for p in positions},
        "neighbor_target_backbone_residues_within_5A": [p + 16 for p, d in enumerate(backbone_distance, 1) if d <= 5],
        "archived_backbone_gate_passed": (sum(d <= 5 for d in backbone_distance) >= 2
                                          and any(backbone_distance[p - 1] <= 5 for p in positions)),
        "min_binder_backbone_to_target_heavy_A": {
            str(p + 16): float(cdist(binder, [a.coord for a in list(m["C"])[p - 1]
                                             if a.element not in ("H", "D")]).min())
            for p in positions
        },
    }


def main():
    s = BOLTZ / "stage-counts.json"
    b = BOLTZ / "complex-observations.json"
    bs = BOLTZ / "screen-diagnostics.json"
    p = PX / "decisions.json"
    r = SECONDARY / "stage-counts.json"
    cond = SECONDARY / "conditioning.json"
    secondary = read(cond)
    assert secondary["secondary_target_chain"] == "B"
    positions = secondary["secondary_structure_indices"]
    diag = {x["candidate"]: x for x in read(bs)}
    original = [
        {
            "id": x["candidate"],
            "seed": x["seed"],
            "binder_RMSD_A": x["to_design"]["binder_RMSD_A"],
            "contact_Jaccard": x["to_design"]["Jaccard"],
            "best_pair_min": x["best_pair_min"],
            "binder_backbone_burial_A2": diag[x["candidate"]]["geometry_gate_binder_burial_A2"],
            "admissible_pairs_either_PAE_direction": sum(
                d["target_to_binder_low_pae"] + d["binder_to_target_low_pae"]
                for d in diag[x["candidate"]]["directional_PAE"].values()
            ),
        }
        for x in read(b) if "to_design" in x
    ]
    source = sorted((SECONDARY / "outputs/intermediate_designs").glob("design_*.cif"))
    inverse = sorted((SECONDARY / "outputs/intermediate_designs_inverse_folded").glob("design_*.cif"))
    assert len(source) == 2 and len(inverse) == 4
    secondary_rows = {
        "raw_before_inverse": [second_target(x, positions) for x in source],
        "inverse": [second_target(x, positions) for x in inverse],
    }
    decision = [
        {
            "id": x["id"],
            "local_seed46_ipSAE10": x["seed46"],
            "pose_RMSD_A": x["geometry46"]["anchor_RMSD_A"],
            "design_contact_recovery": x["geometry46"]["anchor_contact_recovery"],
            "passed": x["gate46"],
        }
        for x in read(p)
    ]
    report = {
        "boltzgen_primary": {
            "inputs": [reference(x) for x in (s, b, bs)],
            "counts": read(s),
            "paired_complex_failures": original,
        },
        "boltzgen_two_subunit": {
            "inputs": [reference(x) for x in (r, cond)],
            "counts": read(r),
            "anchor_atom_scope": "The archived secondary gate uses target and binder N/CA/C/O and requires at least one hotspot plus two neighbor residues within 5 A. A separate target-heavy/binder-backbone result shows individual side-chain proximity.",
            **secondary_rows,
        },
        "pxdesign_seed46": {"input": reference(p), "outcomes": decision},
        "decisions_applied_to_rfd3_motif": [
            "The BoltzGen and PXDesign examples show that generic burial and an acceptable single-chain fold alone do not establish a replayed interface.",
            "Measure direct contacts on the intended two protomers in raw and normalized coordinates and compare matched atoms across processing.",
            "Require at least 3 directly retained motif-contact residues of each intended protomer and at least 70% recurrence of the source contact set. These are pilot prefilters, not official validated thresholds.",
            "Pilot contact requirements use the source fixed_2 motif. The independent ESMFold2 design and repeat gates still apply after single-chain folding."
        ],
    }
    dest = HERE / "archive-calibration.json"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    tmp.replace(dest)
    print(json.dumps({
        "primary_complex_failures": len(original),
        "secondary_anchor_distances_raw": [r["min_binder_backbone_to_target_heavy_A"]
                                           for r in secondary_rows["raw_before_inverse"]],
        "pxdesign_complete": len(decision),
        "pxdesign_passed": sum(x["passed"] for x in decision),
    }))

if __name__ == "__main__":
    main()

