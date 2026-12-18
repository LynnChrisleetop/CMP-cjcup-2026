"""Check the installed ColabDesign target features and selected hotspot mapping on CPU."""
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
opt = HERE.parents[6] / "opt"
sys.path.insert(0, str(opt / "BindCraft"))
import jax
import jaxlib
import colabdesign
import pyrosetta
import functions
from colabdesign.af.prep import prep_pdb, prep_pos

assert [d.platform for d in jax.devices()] == ["cpu"]
target = json.loads((HERE / "target.json").read_text())
advanced = json.loads((HERE / "bounded-advanced.json").read_text())
features = prep_pdb(target["starting_pdb"], chain=target["chains"], ignore_missing=[True, True, True])
counts = dict(Counter(features["idx"]["chain"]))
assert counts == {"A": 180, "B": 180, "C": 180}
indices = prep_pos(target["target_hotspot_residues"], **features["idx"])["pos"]
assert len(indices) == len(set(indices)) == len(target["target_hotspot_residues"].split(","))
resolved = [f'{features["idx"]["chain"][i]}{int(features["idx"]["residue"][i])}' for i in indices]
assert set(resolved) == set(target["target_hotspot_residues"].split(","))
pyrosetta.init(f'-ignore_unrecognized_res -ignore_zero_occupancy -mute all -holes:dalphaball {advanced["dalphaball_path"]} -corrections::beta_nov16 true -relax:default_repeats 1')
pose = pyrosetta.pose_from_pdb(target["starting_pdb"])
assert pose.total_residue() == 540 and pose.num_chains() == 3
weight_dir = {"original": "weights", "soluble": "weights_soluble"}[advanced["mpnn_weights"]]
selected_weights = Path(colabdesign.__file__).parent / "mpnn" / weight_dir / (advanced["model_path"] + ".pkl")
assert selected_weights.is_file() and selected_weights.stat().st_size > 6_000_000
print(json.dumps(dict(jax=jax.__version__, jaxlib=jaxlib.__version__, device="cpu",
                      native_target_residues=counts, parsed_hotspot_count=len(indices),
                      pyrosetta_pose_chains=pose.num_chains(), protein_mpnn_weights=selected_weights.name)))
