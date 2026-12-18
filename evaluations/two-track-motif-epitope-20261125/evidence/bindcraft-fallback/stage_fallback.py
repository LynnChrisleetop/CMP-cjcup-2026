"""Stage a bounded historical-face fallback using verified archived coordinates."""
import itertools
import os
import sys
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBIO, Select

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from archive_audit import ROOT, EVAL, CAL, PRIMARY_PATH, parser, seq_hash, ca_and_seq, kabsch, json, sha

TOOL = ROOT.parents[2] / "opt/BindCraft"
CHAINS = ("A", "B", "C")
INPUT = CAL / "registration/TL1A-target-input-manifest.json"
SOURCES = {
    55: EVAL / "tl1a-prospective-20261123/seed55/tl_prospective_fixed_2/model.pdb",
    61: PRIMARY_PATH["TL1A"],
    62: CAL / "TL1A-interface/inference/seed62/tl_prospective_fixed_2/model.pdb",
}
ANCHOR_SEED = 61
MAX_ATTEMPTS = 4

class ExactTarget(Select):
    def accept_chain(self, chain):
        return chain.id in CHAINS

def save_json(filename, value):
    (HERE / filename).write_text(json.dumps(value, indent=2) + "\n")

def heavy_contacts(model_path, target_chain):
    model = parser.get_structure("probe", model_path)[0]
    binder_atoms = [a.coord for a in model["D"].get_atoms() if a.element not in ("H", "D")]
    by_res = {}
    for res in model[target_chain]:
        atoms = [a.coord for a in res.get_atoms() if a.element not in ("H", "D")]
        d = float(cdist(atoms, binder_atoms).min())
        if d < 4.5:
            by_res[int(res.id[1])] = d
    return by_res

reference = ca_and_seq(SOURCES[ANCHOR_SEED])[1]
structure = parser.get_structure("reference", SOURCES[ANCHOR_SEED])[0]
manifest = json.loads(INPUT.read_text())
assert list(CHAINS) == manifest["full_evaluation_target_chains"]
source_rows, support = [], Counter()
for seed, path in SOURCES.items():
    ids, ca, sequences = ca_and_seq(path)
    assert ids == list(CHAINS) + ["D"], (seed, ids)
    assert all(seq_hash(sequences[ch]) == manifest["target_sequence_sha256"] for ch in CHAINS), seed
    assert all(len(sequences[ch]) == manifest["residues_per_chain"] for ch in CHAINS), seed
    assert all([r.id for r in parser.get_structure("p", path)[0][ch]] == [r.id for r in structure[ch]] for ch in CHAINS), seed
    query = np.concatenate([ca[ch][16:180] for ch in CHAINS])
    mappings = []
    for permutation in itertools.permutations(CHAINS):
        target = np.concatenate([reference[ch][16:180] for ch in permutation])
        rotation, shift, target_rmsd = kabsch(query, target)
        if target_rmsd <= 3:
            binder_rmsd = np.sqrt(np.mean(np.sum((ca["D"] @ rotation + shift - reference["D"]) ** 2, axis=1)))
            mappings.append((float(binder_rmsd), target_rmsd, permutation))
    binder_rmsd, target_rmsd, permutation = min(mappings)
    assert binder_rmsd < 3, (seed, binder_rmsd)
    contacts = {dst: heavy_contacts(path, src) for src, dst in zip(CHAINS, permutation)}
    support.update((ch, pos) for ch in contacts for pos in contacts[ch])
    source_rows.append(dict(seed=seed, relative_path=str(path.relative_to(ROOT)), sha256=sha(path),
                            permutation=dict(zip(CHAINS, permutation)), binder_rmsd=binder_rmsd, target_rmsd=target_rmsd,
                            heavy_contacts_4p5A=contacts))
consensus = sorted((ch, pos) for (ch, pos), count in support.items() if count == len(SOURCES))
assert 3 <= len(consensus) <= 30
for ch, pos in consensus:
    assert (" ", pos, " ") in structure[ch]
hotspots = ",".join(f"{ch}{pos}" for ch, pos in consensus)
output = HERE / "target-A-B-C.pdb"
writer = PDBIO()
writer.set_structure(structure)
writer.save(str(output), select=ExactTarget())
ids, _ca, sequences = ca_and_seq(output)
assert ids == list(CHAINS)
assert all(seq_hash(seq) == manifest["target_sequence_sha256"] for seq in sequences.values())

target_settings = dict(design_path=str(HERE / "design-run"), binder_name="tl1a_bc_history_face",
                       starting_pdb=str(output), chains="A,B,C", target_hotspot_residues=hotspots,
                       lengths=[68, 92], number_of_final_designs=4)
save_json("target.json", target_settings)
advanced = json.loads((TOOL / "settings_advanced/default_4stage_multimer.json").read_text())
advanced.update(num_seqs=2, max_trajectories=MAX_ATTEMPTS, af_params_dir=str(TOOL),
                dssp_path=str(TOOL / "functions/dssp"), dalphaball_path=str(TOOL / "functions/DAlphaBall.gcc"))
assert all(os.access(advanced[x], os.X_OK) for x in ("dssp_path", "dalphaball_path"))
save_json("bounded-advanced.json", advanced)
original = TOOL / "bindcraft.py"
source = original.read_text()
anchor = "while True:\n    ### check if we have the target number of binders"
assert source.count(anchor) == 1
source = source.replace(anchor, f"while True:\n    if trajectory_n > {MAX_ATTEMPTS}:\n"
                              "        print('Attempt cap reached')\n        break\n"
                              "    ### check if we have the target number of binders")
bounded = HERE / "bindcraft-bounded.py"
bounded.write_text(source)
compile(source, str(bounded), "exec")
checkpoints = {}
for flavor in ("multimer_v3", "ptm"):
    for model_id in range(1, 6):
        path = TOOL / f"params/params_model_{model_id}_{flavor}.npz"
        with zipfile.ZipFile(path) as z:
            member_count = len(z.namelist())
        assert member_count > 1 and path.stat().st_size > 300_000_000
        checkpoints[path.name] = dict(bytes=path.stat().st_size, npz_member_count=member_count)
save_json("fallback-evidence.json", dict(
    disposition="staged; schedule only if the RFD motif route fails the geometry decision",
    observation="generation configuration, not official or independent validation",
    target_sequence_sha256=manifest["target_sequence_sha256"], target_coords_sha256=sha(output),
    residues_per_chain=manifest["residues_per_chain"], target_chains=list(CHAINS),
    hotspots=hotspots, hotspot_derivation="heavy atom distance <4.5 A in every accepted symmetry-aligned reference seed",
    historical_source_models=source_rows, design_condition="independent backbone on historical face",
    source_sha256=sha(original), bounded_entry_sha256=sha(bounded), max_attempts=MAX_ATTEMPTS,
    weights=checkpoints))
print(json.dumps({"target_chains": ids, "hotspot_count": len(consensus), "reference_count": len(source_rows),
                  "checkpoint_count": len(checkpoints), "attempt_cap": MAX_ATTEMPTS}))
