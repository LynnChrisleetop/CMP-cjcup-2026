import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import time

import jax
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
import functions as bc
from functions import colabdesign_utils as bcd
from colabdesign import mk_afdesign_model

HERE = Path(__file__).resolve().parent
OPT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt")
AUDIT = json.loads((HERE.parent / "matched-input-audit.json").read_text())
TARGET = AUDIT["target_file"]
HOTSPOTS = ",".join(AUDIT["hotspots_in_model_numbering"])
LENGTHS = [180, 180, 180, 80]
SEEDS = (6901, 6902, 6903, 6904)
PDB = PDBParser(QUIET=True)


def write(path, value):
    dest = Path(path)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(dest)


def full_trimer_features(model):
    # BindCraft/ColabDesign keep one contiguous target slice for binder loss and
    # serialization. Keep that slice and give the multimer network real chain IDs.
    assert [int(x) for x in model._pdb["lengths"]] == LENGTHS[:3], model._pdb["lengths"]
    ch = np.asarray(model._pdb["idx"]["chain"])
    expected = np.repeat(list("ABC"), LENGTHS[:3])
    assert np.array_equal(ch, expected), "unexpected ColabDesign target order"
    assert [model._target_len, model._binder_len] == [540, 80]
    available = model._inputs
    available["asym_id"] = np.repeat(np.arange(4), LENGTHS)
    available["entity_id"] = np.repeat([0, 0, 0, 1], LENGTHS)
    available["sym_id"] = np.repeat([0, 1, 2, 0], LENGTHS)
    for name in ("asym_id", "entity_id", "sym_id"):
        assert available[name].shape == (620,)
    mask = model.opt["hotspot"]
    positions = sorted(int(k) for k in mask)
    observed = [f"{ch[k]}{model._pdb['idx']['residue'][k]}" for k in positions]
    assert set(observed) == set(HOTSPOTS.split(",")), (observed, HOTSPOTS)
    return {
        "selected_source_chains": "ABC",
        "target_length_by_source_chain": model._pdb["lengths"],
        "network_asym_id": [int(available["asym_id"][i]) for i in (0, 180, 360, 540)],
        "network_entity_id": [int(available["entity_id"][i]) for i in (0, 180, 360, 540)],
        "network_sym_id": [int(available["sym_id"][i]) for i in (0, 180, 360, 540)],
        "hotspots": observed,
    }


def adapter(progress_prefix=None):
    def make(*args, **options):
        model = mk_afdesign_model(*args, **options)
        original = model.prep_inputs

        def prepare(*a, **config):
            original(*a, **config)
            result = full_trimer_features(model)
            write(HERE / "feature-preflight.json" if progress_prefix is None
                  else progress_prefix.with_suffix(".features.json"), result)
        model.prep_inputs = prepare

        if progress_prefix is not None:
            for method in ("design_logits", "design_soft", "design_hard", "design_pssm_semigreedy"):
                native = getattr(model, method)

                def save_after(*a, native=native, method=method, **config):
                    value = native(*a, **config)
                    partial = progress_prefix.with_suffix(f".{method}.partial.pdb")
                    model.save_pdb(str(partial))
                    return value
                setattr(model, method, save_after)
        return model
    return make


def configuration():
    prior = HERE.parents[2] / "two-track-motif-epitope-20261125/evidence/bindcraft-fallback/bounded-advanced.json"
    cfg = json.loads(prior.read_text())
    cfg.update(use_i_ptm_loss=False, save_design_animations=False,
               save_design_trajectory_plots=False, optimise_beta=False,
               enable_mpnn=False, sample_models=False)
    return cfg


def run(args):
    cfg = configuration()
    if args.preflight:
        Model = adapter()
        model = Model(protocol="binder", debug=False, data_dir=str(OPT / "BindCraft"),
                      use_multimer=True, num_recycles=1, model_names=["model_1_multimer_v3"])
        model.prep_inputs(pdb_filename=TARGET, chain="A,B,C", binder_len=80,
                          hotspot=HOTSPOTS, seed=SEEDS[0], rm_aa=cfg["omit_AAs"])
        print((HERE / "feature-preflight.json").read_text())
        return

    assert any(device.platform == "gpu" for device in jax.devices())
    design_paths = bc.generate_directories(str(HERE / "design-run"))
    filter_path = OPT / "BindCraft/settings_filters/default_filters.json"
    failure_csv = HERE / "design-run/failure.csv"
    bc.generate_filter_pass_csv(str(failure_csv), str(filter_path))
    models, _, _ = bc.load_af2_models(True)
    write(HERE / "bound-settings.json", {
        "target": TARGET, "chains": "A,B,C", "hotspots": HOTSPOTS, "length": 80,
        "seeds": SEEDS, "computational_arm": "native BindCraft hallucinated sequences",
        "advanced": cfg,
    })
    results = []
    raw = HERE / "raw"
    raw.mkdir(exist_ok=True)
    for seed in SEEDS:
        start = time.monotonic()
        tag = f"tl_bc69_{seed}"
        bcd.mk_afdesign_model = adapter(raw / tag)
        print("Starting", tag, flush=True)
        trajectory = bcd.binder_hallucination(
            tag, TARGET, "A,B,C", HOTSPOTS, 80, seed, cfg["weights_helicity"],
            models, dict(cfg), design_paths, str(failure_csv),
        )
        reason = trajectory.aux["log"]["terminate"]
        subdirectory = f"Trajectory/{reason}" if reason else "Trajectory"
        path = Path(design_paths[subdirectory]) / f"{tag}.pdb"
        assert path.is_file() and path.stat().st_size > 0, path
        destination = raw / f"{tag}.pdb"
        shutil.copyfile(path, destination)
        sequence = trajectory.get_seq(get_best=True)[0]
        m = PDB.get_structure(tag, destination)[0]
        assert [len(m[c]) for c in m.child_dict] == [540, 80], [len(c) for c in m]
        assert "".join(seq1(r.resname) for r in m["B"]) == sequence
        results.append({
            "id": tag, "seed": seed, "sequence": sequence, "binder_chain": "B",
            "source": str(destination), "trajectory_elapsed_s": time.monotonic() - start,
            "termination": reason,
            "binder_plddt": float(bcd.get_best_plddt(trajectory, 80)),
            "source_sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
        })
        write(HERE / "native-trajectory.json", results)
        print(tag, "saved", reason or "successful", flush=True)
        del trajectory


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--preflight", action="store_true")
    run(parser.parse_args())

