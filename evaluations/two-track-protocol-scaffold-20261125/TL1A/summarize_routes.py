import collections
from datetime import datetime
import json
from pathlib import Path
import sys

from Bio.PDB import PDBParser
import numpy as np
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
PDB = PDBParser(QUIET=True)


def read(path, missing=None):
    if not path.is_file():
        return missing
    return json.loads(path.read_text())


def records(location):
    if location.is_file():
        return [json.loads(l) for l in location.read_text().splitlines() if l]
    return []


def dump(path, values):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(values, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def coordinates(m, chain, allow):
    return {
        (r.id[1], a.name): a.coord
        for r in m[chain]
        for a in r
        if r.id[0] == " " and a.element not in ("H", "D") and (allow is None or a.name in allow)
    }


def contact_set(target, binder, target_scope, binder_scope):
    x, y = [target[k] for k in target_scope], [binder[k] for k in binder_scope]
    dist = cdist(x, y)
    return {(target_scope[i][0], binder_scope[j][0]) for i, j in zip(*np.where(dist < 4.5))}


def contact_metrics(known, predicted, map_to_source):
    design, output = [coordinates(m, "D", None) for m in (known, predicted)]
    shared_binder = sorted(set(design) & set(output))
    assert len(shared_binder) >= 80 * 4
    inverse = dict(zip(map_to_source, "ABC"))
    result = {}
    for canonical, actual in inverse.items():
        proposed, refolded = [coordinates(m, ch, None)
                              for m, ch in ((known, canonical), (predicted, actual))]
        common = sorted(set(proposed) & set(refolded))
        baseline = contact_set(proposed, design, common, shared_binder)
        current = contact_set(refolded, output, common, shared_binder)
        result[canonical] = {
            "refold_target_chain": actual,
            "common_binder_heavy_atoms": len(shared_binder),
            "common_target_heavy_atoms": len(common),
            "design_contact_pairs": len(baseline),
            "refold_contact_pairs": len(current),
            "intersection": len(baseline & current),
            "contact_Jaccard": len(baseline & current) / len(baseline | current) if baseline or current else None,
        }
    return result


def gpu_seconds(folder):
    path = folder / "generator.log"
    state = read(folder / "generation-state.json", {})
    if not state or not path.is_file():
        return None
    start = datetime.fromisoformat(path.read_text().splitlines()[0])
    return (datetime.fromisoformat(state["updated_utc"]) - start).total_seconds()


def route_summary(route):
    folder = HERE / route
    here = read(folder / "decisions.json")
    if here is None:
        raise ValueError(f"{route} common evaluator did not complete")
    geometry = read(folder / ("geometry-and-inverse.json" if route == "rfd3" else "geometry.json"), [])
    monomer = read(folder / "monomer/results.json", {})
    lineages = read(folder / "ledger-proposals.json", [])
    actual = read(folder / "nominations.json", [])
    qualified = here.get("qualified", [])
    priority = read(folder / "exploration-draw.json", {})
    if priority:
        flags = {r["id"]: r.get("nomination_role") for r in actual}
        by_role = [cid for cid, tag in flags.items() if tag and tag.startswith("stratified_exploration")]
        priority.update(actual_full_complex_ids=list(flags), actual_exploration_ids=by_role,
                        transferred_or_unfilled=not bool(by_role), monomer_results={k: m["passed"] for k, m in monomer.items()})
    diagnostics = []
    line = {x["id"]: x for x in lineages}
    for x in here.get("observations", []):
        cid, seed = x["candidate"], x["seed"]
        hypo = PDB.get_structure(cid + " design", line[cid]["source"])[0]
        result = folder / "inference" / f"seed{seed}" / cid / "model.pdb"
        predicted = PDB.get_structure(cid + " prediction", result)[0]
        pose = x["pose_to_source"]
        diagnostics.append({
            "id": cid, "seed": seed, "parent": x["parent"], "design_aligned_binder_RMSD_A": pose["binder_rmsd_A"],
            "design_aligned_CA_Jaccard": pose["jaccard"], "cross_chain_hard_overlaps": x["hard_overlaps"],
            "direction_score_delta": x["delta"],
            "common_heavy_atom_design_to_full_refold_contacts": contact_metrics(hypo, predicted, pose["chain_map"]),
            "remaining_lanes": x["remaining_lanes"],
        })
    g = [
        {k: v for k, v in row.items()
         if k in ("id", "prototype", "stop", "reason", "accepted", "geometry_pass", "rejection_reasons")}
        for row in geometry
    ]
    raw_suffix = "*_model_0.cif.gz" if route == "rfd3" else "tl_bc69_*.pdb"
    raw_filenames = [p.name for p in sorted((folder / "raw").glob(raw_suffix)) if ".partial." not in p.name]
    events = records(folder / "gpu-events.jsonl")
    return {
        "route": route,
        "generation_status": read(folder / "generation-state.json", {}),
        "generation_limit_each_arm_seconds": 1800,
        "generation_command_wall_seconds": gpu_seconds(folder),
        "max_complete_generator_prototypes": 4,
        "generated_completed": len(raw_filenames),
        "raw_filenames": raw_filenames,
        "generator_and_geometry_decisions": g,
        "monomer_evaluated": len(monomer),
        "monomer_pass": sum(m["passed"] for m in monomer.values()),
        "full_complex_families": len(actual),
        "full_complex_gpu_wall_seconds": sum(x["wall_seconds"] for x in events),
        "new_predictions": sum(len(x["new_ids"]) for x in events),
        "holdout_qualifiers": qualified,
        "exploration": priority,
        "refold_contact_diagnostics": diagnostics,
        "limits": "Identical upper bounds on GPU generation time and full-target slots. Actual spent time and produced counts are recorded by arm.",
    }


def main():
    routes = sys.argv[1:] or ["rfd3", "bindcraft"]
    results = [route_summary(r) for r in routes]
    for result in results:
        out = HERE / result["route"] / "matched-stage-summary.json"
        dump(out, result)
        print({k: v for k, v in result.items() if k in (
            "route", "generated_completed", "monomer_evaluated", "monomer_pass",
            "full_complex_families", "holdout_qualifiers", "generation_command_wall_seconds")})
    if set(routes) == {"rfd3", "bindcraft"}:
        dump(HERE / "scaffold-arm-comparison.json", results)


if __name__ == "__main__":
    main()

