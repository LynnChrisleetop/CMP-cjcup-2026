import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from screen_and_inverse import ca_coordinates, data, fit, heavy, pdb

HERE = Path(__file__).resolve().parent


def read(f):
    return json.loads((HERE / f).read_text())


def measure(info, observation):
    pred_path = HERE / "inference" / f"seed{observation['seed']}" / info["id"]
    source = pdb.get_structure("design", info["source"])[0]
    prediction = pdb.get_structure("prediction", pred_path / "model.pdb")[0]
    pose = observation["pose_to_source"]
    predicted_name = dict(zip(pose["chain_map"], "ABC"))
    original_target = np.concatenate([ca_coordinates(source[c])[16:] for c in "ABC"])
    model_target = np.concatenate([ca_coordinates(prediction[predicted_name[c]])[16:] for c in "ABC"])
    rotation, shift, target_rms = fit(model_target, original_target)
    assert abs(target_rms - pose["target_rmsd_A"]) < 0.002
    with np.load(pred_path / "confidence-native.npz") as saved:
        pae = saved["pae_angstrom"].copy()
    indices = dict(zip(data["source_motif_positions"], info["motif_positions"]))
    result = []
    for region, contacts in zip(data["source_motif_segments"], data["paired_contacts_by_source_segment"]):
        positions = [indices[x] for x in region]
        design_c = ca_coordinates(source["D"])[np.array(positions) - 1]
        fitted_c = ca_coordinates(prediction["D"])[np.array(positions) - 1]
        delta = fitted_c @ rotation + shift - design_c
        pairs = []
        for ch, i, old_j in contacts:
            pred_ch = predicted_name[ch]
            j = indices[old_j]
            a, b = heavy([prediction[pred_ch][i]]), heavy([prediction["D"][j]])
            match = cdist([z.coord for z in a], [z.coord for z in b])
            d = float(match.min())
            d_ref = float(cdist([x.coord for x in heavy([source[ch][i]])],
                               [x.coord for x in heavy([source["D"][j]])]).min())
            target_idx, binder_idx = 180 * "ABC".index(pred_ch) + i - 1, 540 + j - 1
            pairs.append({
                "reference_chain": ch, "predicted_chain": pred_ch,
                "target_position": i, "binder_position": j, "source_motif_binder_position": old_j,
                "predicted_distance_A": d, "designed_distance_A": d_ref,
                "reproduced_on_prediction_4p5A": d < 4.5, "designed_4p5A": d_ref < 4.5,
                "hard_atom_pairs_lt_1p5A": int(np.count_nonzero(match < 1.5)),
                "target_to_binder_PAE_A": float(pae[target_idx, binder_idx]),
                "binder_to_target_PAE_A": float(pae[binder_idx, target_idx]),
            })
        by_protomer = {}
        for c in "AC":
            s = [x for x in pairs if x["reference_chain"] == c]
            retained = [x for x in s if x["reproduced_on_prediction_4p5A"]]
            if s:
                k = ("target_to_binder_PAE_A", "binder_to_target_PAE_A")
                by_protomer[c] = {
                    "expected_contacts": len(s),
                    "predicted_retained": len(retained),
                    "both_direction_below10_retained": sum(all(a[v] < 10 for v in k) for a in retained),
                    "median_PAE_all_expected_pairs_A": {v: float(np.median([a[v] for a in s])) for v in k},
                    "median_PAE_retained_pairs_A": {v: float(np.median([a[v] for a in retained])) if retained else None
                                                   for v in k},
                }
        result.append({
            "source_segment_positions": region, "generated_segment_positions": positions,
            "segment_local_CA_RMSD_A": fit(fitted_c, design_c)[2],
            "segment_CA_RMSD_after_target_alignment_A": float(np.sqrt(np.mean(np.sum(delta ** 2, axis=1)))),
            "expected_contacts": len(pairs), "designed_contacts_4p5A": sum(x["designed_4p5A"] for x in pairs),
            "refold_contacts_4p5A": sum(x["reproduced_on_prediction_4p5A"] for x in pairs),
            "protomer": by_protomer, "per_pair": pairs,
        })
    return {
        "id": info["id"], "seed": observation["seed"], "prediction_id_to_reference_chain": pose["chain_map"],
        "input_design": str(info["source"]), "predicted_unrelaxed_pdb": str(pred_path / "model.pdb"),
        "matched_parent": observation["parent"], "full_binder_CA_RMSD_A": pose["binder_rmsd_A"],
        "target_core_RMSD_A": target_rms, "full_CA_Jaccard": pose["jaccard"],
        "severe_crosschain_atom_count": observation["hard_overlaps"], "score_delta": observation["delta"],
        "segments": result,
        "disposition": "Internal geometric diagnostic; screen score below the independent-arm threshold. No holdout or draft promotion.",
    }


def main():
    proposals = {x["id"]: x for x in read("ledger-proposals.json")}
    results = [measure(proposals[x["candidate"]], x) for x in read("observations.json")]
    path = HERE / "dual-motif-full-reproduction.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)
    for r in results:
        print(r["id"], [(s["source_segment_positions"], s["refold_contacts_4p5A"], s["expected_contacts"],
                         s["segment_CA_RMSD_after_target_alignment_A"], s["protomer"])
                        for s in r["segments"]])


if __name__ == "__main__":
    main()

