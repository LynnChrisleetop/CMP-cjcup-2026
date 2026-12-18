import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist

from screen_and_inverse import ca_coordinates, cif, fit, pdb

HERE = Path(__file__).resolve().parent


def rms_deviation(d):
    return float(np.sqrt(np.mean(np.square(d))))


def measure(row, record):
    design = pdb.get_structure("design", row["source"])[0][row["binder_chain"]]
    refold = cif.get_structure("refold", record["prediction_path"])[0]["A"]
    backbone, predicted = ca_coordinates(design), ca_coordinates(refold)
    assert len(backbone) == len(predicted) == len(row["sequence"])
    motif = np.array(row["motif_positions"], dtype=int) - 1
    nonmotif = np.setdiff1d(np.arange(len(backbone)), motif)
    rot, trans, rms = fit(predicted, backbone)
    delta = np.linalg.norm(predicted @ rot + trans - backbone, axis=1)
    local_rot, local_trans, local_rms = fit(predicted[motif], backbone[motif])
    from_anchor = np.linalg.norm(predicted @ local_rot + local_trans - backbone, axis=1)
    confidence = np.array([r["CA"].bfactor for r in refold])
    if confidence.max() <= 1.01:
        confidence *= 100
    assert abs(float(confidence.mean()) - record["plddt"]) < 1.0
    return {
        "id": row["id"],
        "monomer_stage_passed": record["passed"],
        "all_residues_plddt": record["plddt"],
        "motif_CA_plddt_mean": float(confidence[motif].mean()),
        "nonmotif_CA_plddt_mean": float(confidence[nonmotif].mean()),
        "global_CA_RMSD_A": rms,
        "motif_CA_RMSD_on_global_alignment_A": rms_deviation(delta[motif]),
        "motif_CA_RMSD_on_own_alignment_A": local_rms,
        "motif_internal_CA_distance_RMSE_A": rms_deviation(pdist(predicted[motif]) - pdist(backbone[motif])),
        "nonmotif_CA_RMSD_after_motif_alignment_A": rms_deviation(from_anchor[nonmotif]),
        "motif_positions": row["motif_positions"],
        "source_refold_sha256": hashlib.sha256(Path(record["prediction_path"]).read_bytes()).hexdigest(),
        "per_residue_CA": [
            {"position": i + 1, "global_alignment_deviation_A": float(d), "plddt": float(v)}
            for i, (d, v) in enumerate(zip(delta, confidence))
        ],
    }


def main():
    panel = json.loads((HERE / "selected.json").read_text())
    scores = json.loads((HERE / "monomer/results.json").read_text())
    rows = [measure(x, scores[x["id"]]) for x in panel]
    result = {
        "scope": "Monomer predictions at seed64. Motif self-alignment measures local conformation; global alignment measures placement. Neither reports binding.",
        "rows": rows,
    }
    dest = HERE / "monomer/motif-reproduction.json"
    temp = dest.with_suffix(".tmp")
    temp.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    temp.replace(dest)
    for row in rows:
        print({k: v for k, v in row.items() if k not in ("per_residue_CA", "source_refold_sha256")})


if __name__ == "__main__":
    main()

