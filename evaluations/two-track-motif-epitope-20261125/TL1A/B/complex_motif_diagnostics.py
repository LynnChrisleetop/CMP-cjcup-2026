import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from screen_and_inverse import ca_coordinates, data, fit, heavy, pdb

HERE = Path(__file__).resolve().parent


def measure(row, obs):
    source = pdb.get_structure("design", row["source"])[0]
    prediction_path = HERE / "inference" / f"seed{obs['seed']}" / row["id"]
    prediction = pdb.get_structure("predicted", prediction_path / "model.pdb")[0]
    inverse = dict(zip(obs["pose_to_source"]["chain_map"], "ABC"))
    normal = np.concatenate([ca_coordinates(source[ch])[16:] for ch in "ABC"])
    actual = np.concatenate([ca_coordinates(prediction[inverse[ch]])[16:] for ch in "ABC"])
    rot, trans, rms = fit(actual, normal)
    assert abs(rms - obs["pose_to_source"]["target_rmsd_A"]) < 0.01
    indices = np.asarray(row["motif_positions"]) - 1
    basis = ca_coordinates(source["D"])[indices]
    forecast = ca_coordinates(prediction["D"])[indices]
    local = fit(forecast, basis)[2]
    target_aligned = float(np.sqrt(np.mean(np.sum((forecast @ rot + trans - basis) ** 2, axis=1))))
    idx = dict(zip(data["source_motif_positions"], row["motif_positions"]))
    with np.load(prediction_path / "confidence-native.npz") as native:
        pae = native["pae_angstrom"].copy()
    contact_rows = []
    for ch, i, j in data["paired_source_contacts"]:
        dres = idx[j]
        predicted_ch = inverse[ch]
        x, y = heavy([prediction[predicted_ch][i]]), heavy([prediction["D"][dres]])
        distance = float(cdist([a.coord for a in x], [a.coord for a in y]).min())
        target_index = ("ABC".index(predicted_ch) * 180) + i - 1
        binder_index = 540 + dres - 1
        contact_rows.append({
            "reference_target_chain": ch,
            "predicted_target_chain": predicted_ch,
            "target_position": i,
            "binder_position": dres,
            "distance_A": distance,
            "reproduced": distance < 4.5,
            "target_to_binder_PAE_A": float(pae[target_index, binder_index]),
            "binder_to_target_PAE_A": float(pae[binder_index, target_index]),
        })
    by_chain = {}
    keys = ("target_to_binder_PAE_A", "binder_to_target_PAE_A")
    for ch in "AC":
        contacts = [r for r in contact_rows if r["reference_target_chain"] == ch]
        retained = [r for r in contacts if r["reproduced"]]
        by_chain[ch] = {
            "intended": len(contacts),
            "reproduced_4p5A": len(retained),
            "median_PAE_A_all_intended_contacts": {k: float(np.median([r[k] for r in contacts])) for k in keys},
            "median_PAE_A_retained_contacts": {k: float(np.median([r[k] for r in retained])) if retained else None for k in keys},
        }
    return {
        "id": row["id"], "seed": obs["seed"],
        "prediction_path": str(prediction_path),
        "target_mapping_design_to_prediction": inverse,
        "motif_CA_RMSD_on_own_alignment_A": local,
        "motif_CA_RMSD_after_align_target_A": target_aligned,
        "contact_summary": by_chain,
        "per_intended_contact_distances_and_PAE": contact_rows,
    }


def main():
    panel = {r["id"]: r for r in json.loads((HERE / "selected.json").read_text())}
    observations = json.loads((HERE / "observations.json").read_text())
    result = [measure(panel[o["candidate"]], o) for o in observations]
    dest = HERE / "complex-motif-reproduction.json"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    tmp.replace(dest)
    for row in result:
        print({k: v for k, v in row.items() if k != "per_intended_contact_distances_and_PAE"})


if __name__ == "__main__":
    main()

