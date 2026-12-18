"""Portable Mol-1 inference with explicit MSA policy and recorded parameters."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

ROOT = Path('/pyg-vepfs/public/qlw/Nuclease-bench/mol1_20261118/Mol-1')
sys.path.insert(0,'/pyg-vepfs/public/qlw/Nuclease-bench/mol1_20261118/Mol-1/scripts/runtime')
MSA_FIELDS = ("unpairedMsaPath", "pairedMsaPath")
PRESETS = {
    "standard": ["--infer_setting.chunk_size", "128", "--model.msa_module.msa_chunk_size", "256"],
    "low-memory": [
        "--infer_setting.chunk_size", "32", "--model.msa_module.msa_chunk_size", "128",
        "--infer_setting.msa_pair_transition_chunk_size", "32",
        "--infer_setting.trunk_pairmixer_transition_chunk_size", "32",
        "--infer_setting.trunk_pairformer_transition_chunk_size", "32",
        "--infer_setting.confidence_pair_transition_chunk_size", "32",
        "--infer_setting.diffusion_conditioning_row_chunk_size", "128",
        "--diffusion_cache_mode", "shared", "--trimul_kernel", "torch", "--enable_fusion", "false",
    ],
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_msa(path: Path, sequence: str, allow_single_sequence: bool) -> dict:
    records = []
    current = None
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                if current is not None:
                    records.append(current)
                current = ""
            elif current is None:
                raise ValueError(f"MSA lacks a FASTA header: {path}")
            else:
                current += "".join(c for c in line if not c.islower() and c != ".")
    if current is not None:
        records.append(current)
    if not records or records[0] != sequence:
        raise ValueError(f"MSA query does not match the protein sequence: {path}")
    if any(len(row) != len(sequence) for row in records):
        raise ValueError(f"Inconsistent aligned MSA width: {path}")
    nonquery = {row for row in records[1:] if row != sequence and row.replace("-", "")}
    if not nonquery and not allow_single_sequence:
        raise ValueError(f"MSA has no non-query sequence: {path}; explicitly opt in with --allow-single-sequence")
    return {"path": str(path), "sha256": sha256(path), "rows": len(records), "distinct_non_query_rows": len(nonquery)}


def prepare_input(path: Path, msa_mode: str, allow_single_sequence: bool) -> tuple[list, list]:
    jobs = json.loads(path.read_text())
    if not isinstance(jobs, list) or not jobs:
        raise ValueError("Input must be a non-empty list of Mol-1 jobs")
    names = set()
    evidence = []
    for job in jobs:
        name = job.get("name", "")
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or name in names:
            raise ValueError(f"Job names must be unique safe path components: {name!r}")
        names.add(name)
        if "msaPolicy" in job:
            raise ValueError("msaPolicy is project-specific metadata; remove it and use the explicit MSA flags")
        for number, entity in enumerate(job["sequences"], start=1):
            protein = entity.get("proteinChain")
            if protein is None:
                continue
            if msa_mode == "none":
                for field in MSA_FIELDS:
                    protein.pop(field, None)
                protein.pop("templatesPath", None)
                continue
            supplied = False
            for field in MSA_FIELDS:
                value = protein.get(field)
                if not value:
                    continue
                msa = Path(value).expanduser()
                if not msa.is_absolute():
                    msa = path.parent / msa
                msa = msa.resolve(strict=True)
                record = read_msa(msa, protein["sequence"], allow_single_sequence)
                evidence.append({"job": name, "entity": number, "field": field, **record})
                protein[field] = str(msa)
                supplied = True
            if msa_mode == "supplied" and not supplied:
                raise ValueError(f"{name} entity {number}: supply a local MSA or explicitly choose --msa-mode server/none")
            # Template search is off in this reproducible inference entry point.
            protein.pop("templatesPath", None)
    return jobs, evidence


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", type=Path, required=True)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--preset", choices=PRESETS, default="standard")
    p.add_argument("--msa-mode", choices=["supplied", "server", "none"], default="supplied",
                   help="Default requires supplied MSAs; server explicitly permits public ColabFold search")
    p.add_argument("--allow-single-sequence", action="store_true")
    p.add_argument("--seed", type=int, default=101)
    p.add_argument("--cycles", type=int, default=20)
    p.add_argument("--steps", type=int, default=200)
    p.add_argument("--samples", type=int, default=5)
    p.add_argument("--device", choices=["cuda", "cpu", "auto"], default="cuda")
    p.add_argument("--dry-run", action="store_true", help="Validate input and write the command; do not load weights")
    return p


def run(args: argparse.Namespace) -> Path:
    for name in ("cycles", "steps", "samples"):
        if getattr(args, name) < 1:
            raise ValueError(f"{name} must be positive")
    source = args.input.expanduser().resolve(strict=True)
    jobs, msa = prepare_input(source, args.msa_mode, args.allow_single_sequence)
    output = args.output.expanduser().resolve()
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory must be empty: {output}")
    data = Path(os.environ.get("MOL_ROOT_DIR", str(ROOT / "release_data"))).expanduser().resolve()
    if not args.dry_run:
        for relative in ["checkpoint/mol-1-base.pt", "common/components.cif", "common/components.cif.rdkit_mol.pkl",
                         "common/clusters-by-entity-40.txt", "common/obsolete_release_date.csv"]:
            if not (data / relative).is_file():
                raise FileNotFoundError(f"Missing {data / relative}; run the download command or mount the data directory")
    output.mkdir(parents=True, exist_ok=True)
    resolved_input = output / "input.json"
    resolved_input.write_text(json.dumps(jobs, indent=2) + "\n")
    command = [str(Path(sys.executable).parent / "mol"), "pred", "-i", str(resolved_input), "-o", str(output / "predictions"),
               "--device", args.device, "--seeds", str(args.seed), "--cycle", str(args.cycles), "--step", str(args.steps),
               "--sample", str(args.samples), "--use_msa", str(args.msa_mode != "none").lower(),
               "--use_template", "false", "--need_atom_confidence", "true", "--use_seeds_in_json", "false", *PRESETS[args.preset]]
    settings = {"status": "prepared", "input_sha256": sha256(source), "input_file": str(source),
                "resolved_input_sha256": sha256(resolved_input), "command": command, "preset": args.preset,
                "protocol": {"seed": args.seed, "cycles": args.cycles, "steps": args.steps, "samples": args.samples,
                             "msa_mode": args.msa_mode, "allow_single_sequence": args.allow_single_sequence, "templates": False},
                "msa": msa, "data_directory": str(data), "dry_run": args.dry_run}
    settings_path = output / "run.json"
    settings_path.write_text(json.dumps(settings, indent=2) + "\n")
    if args.dry_run:
        print(json.dumps(settings, indent=2))
        return output
    env = dict(os.environ)
    env["MOL_ROOT_DIR"] = str(data)
    compiler = ROOT / "runtime-tools/.pixi/envs/default/bin/gcc"
    if compiler.is_file():
        env.setdefault("CC", str(compiler))
    for key, value in {"LAYERNORM_TYPE": "torch", "OMP_NUM_THREADS": "8", "MKL_NUM_THREADS": "8",
                       "PYTORCH_CUDA_ALLOC_CONF": "expandable_segments:True"}.items():
        env.setdefault(key, value)
    started = time.monotonic()
    with (output / "prediction.log").open("w") as log:
        process = subprocess.Popen(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        try:
            for line in process.stdout:
                print(line, end="", flush=True)
                log.write(line)
                log.flush()
            code = process.wait()
        except BaseException:
            process.terminate()
            process.wait(timeout=30)
            raise
    settings.update(exit_code=code, elapsed_seconds=time.monotonic() - started, status="inference_failed" if code else "inference_finished")
    settings_path.write_text(json.dumps(settings, indent=2) + "\n")
    if code:
        raise subprocess.CalledProcessError(code, command)
    from validate import validate
    validation = validate(output)
    (output / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    settings["status"] = "validated"
    settings_path.write_text(json.dumps(settings, indent=2) + "\n")
    (output / "COMPLETE").write_text("Prediction outputs passed input/structure integrity validation; accuracy is not established.\n")
    print(f"Validated predictions: {output}", flush=True)
    return output


if __name__ == "__main__":
    run(parser().parse_args())
