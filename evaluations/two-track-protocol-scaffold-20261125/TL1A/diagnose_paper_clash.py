import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
import pyrosetta as prs
from pyrosetta import rosetta as ro
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

HERE = Path(__file__).resolve().parent
PDB = PDBParser(QUIET=True)


def xyz(pose, i, atom):
    v = pose.residue(i).xyz(atom)
    return np.array((v.x, v.y, v.z))


def repack(pose, c, score):
    candidate = pose.clone()
    move = ro.core.kinematics.MoveMap()
    task = ro.core.pack.task.TaskFactory.create_packer_task(candidate)
    task.restrict_to_repacking()
    a, b = [pose.pdb_info().pdb2pose(ch, pos) for ch, pos in ((c, 117), ("D", 31))]
    sites = np.array([xyz(pose, a, "OH"), xyz(pose, b, "NH1")])
    selection = []
    for i in range(1, candidate.size() + 1):
        ca = xyz(candidate, i, "CA")
        if i in (a, b) or np.linalg.norm(sites - ca, axis=1).min() <= 6.0:
            move.set_chi(i, True)
            selection.append((pose.pdb_info().chain(i), pose.pdb_info().number(i)))
        else:
            task.nonconst_residue_task(i).prevent_repacking()
    ro.protocols.minimization_packing.PackRotamersMover(score, task).apply(candidate)
    minimizer = ro.protocols.minimization_packing.MinMover(move, score, "lbfgs_armijo_nonmonotone", 0.02, True)
    minimizer.max_iter(150)
    minimizer.apply(candidate)
    assert candidate.sequence() == pose.sequence()
    shift = max(float(np.linalg.norm(xyz(candidate, i, "CA") - xyz(pose, i, "CA"))) for i in range(1, pose.size() + 1))
    assert shift < 1.0e-5
    return candidate, selection, shift


def inspect(m, chain):
    near = []
    b = [a for a in m["D"].get_atoms() if a.element not in ("D", "H")]
    clashes = 0
    for ch in "ABC":
        t = [a for a in m[ch].get_atoms() if a.element not in ("D", "H")]
        z = cdist([a.coord for a in b], [a.coord for a in t])
        near.extend((ch, t[j].parent.id[1], b[i].parent.id[1]) for i, j in zip(*np.where(z < 4.5)))
        clashes += int((z < 1.5).sum())
    dist = float(np.linalg.norm(m["D"][31]["NH1"].coord - m[chain][117]["OH"].coord))
    return dist, set(near), clashes


def main():
    path = HERE / "a53n-paper-collision-audit.json"
    inputs = json.loads(path.read_text())["results"]
    out = HERE / "collision-repack"
    out.mkdir(exist_ok=True)
    prs.init("-constant_seed -jran 1259 -mute all -no_fconfig")
    score = prs.create_score_function("ref2015")
    results = []
    for item in inputs:
        chain = next(c for c, reference in item["target_chain_map"].items() if reference == "C")
        label = f"{item['profile']}-{item['id']}"
        source = item["sources"][0]["path"]
        pose = prs.pose_from_pdb(source)
        candidate, chosen, shift = repack(pose, chain, score)
        save = out / f"{label}.pdb"
        candidate.dump_pdb(str(save))
        raw = PDB.get_structure(label + "-raw", source)[0]
        fit = PDB.get_structure(label + "-repack", save)[0]
        d0, c0, h0 = inspect(raw, chain)
        d1, c1, h1 = inspect(fit, chain)
        counts = lambda c: {k: sum(pos[0] == k for pos in c) for k in "ABC"}
        result = {
            "profile": item["profile"], "id": item["id"], "source": source,
            "sidechain_repack_model": str(save), "same_neighbor_raw_chain": chain,
            "raw_colliding_distance_A": d0, "repack_distance_A": d1,
            "raw_crosschain_hard_clashes": h0, "repack_crosschain_hard_clashes": h1,
            "max_CA_shift_A": shift, "repacked_residues": chosen,
            "raw_contacts": counts(c0), "repack_contacts": counts(c1),
            "all_contact_pairs_Jaccard": len(c0 & c1) / max(len(c0 | c1), 1),
            "repacked_Tyr117_OH_motion_A": float(np.linalg.norm(raw[chain][117]["OH"].coord - fit[chain][117]["OH"].coord)),
            "repacked_Arg31_NH1_motion_A": float(np.linalg.norm(raw["D"][31]["NH1"].coord - fit["D"][31]["NH1"].coord)),
        }
        results.append(result)
        print({k: v for k, v in result.items() if k not in ("source", "sidechain_repack_model", "repacked_residues")}, flush=True)
    wrapper = {"method": "Local PyRosetta REF2015 rotamer packing and chi minimization, backbone and sequence fixed. Diagnostic only.",
               "results": results}
    (out / "mechanism-summary.json").write_text(json.dumps(wrapper, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

