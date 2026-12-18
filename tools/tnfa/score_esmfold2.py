#!/usr/bin/env python3
"""Score VHH binder sequences under the competition's stated evaluation protocol.

Protocol reproduced as documented by the organiser:
  ESMFold2, 1 seed, 1 sample, no templates, MSA used for the TARGET only,
  the designed chain is folded in single-sequence mode. ipSAE is then computed
  with the pinned ipSAE implementation at PAE cutoffs 10 and 15.

This is an INTERNAL PROXY. The official weights, seed and ipSAE parameters are
not published, so every number produced here is a computational proxy and is
labelled as such in the output.

Design notes
------------
* Target chain count is a first-class parameter: the organiser gives reference
  chains A/B/C for TNF-alpha but the rules only speak of "the target sequence",
  so both monomer (1 copy) and trimer (3 copies) contexts are supported and
  should both be measured.
* Everything is resumable: a binder whose result.json already exists is skipped,
  so the scorer can be killed and restarted without losing work.
* Sharding (--shard i/n) lets several GPUs work the same binder list.
* Per-chain-pair ipSAE is recorded, not just the maximum, so the aggregation
  convention can be revised later without re-running inference.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import string
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_fasta_single(path: Path) -> str:
    chunks, started = [], False
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            started = True
            continue
        if started:
            chunks.append(line.strip())
    seq = "".join(chunks).upper()
    if not seq:
        raise SystemExit(f"no sequence parsed from {path}")
    return seq


def chain_ids(n_target: int) -> tuple[list[str], str]:
    """Target chains A..; binder gets the next letter (never 'D' by accident:
    with a 3-copy target the binder is D, with a 1-copy target it is B)."""
    target = [string.ascii_uppercase[i] for i in range(n_target)]
    binder = string.ascii_uppercase[n_target]
    return target, binder


def parse_ipsae_table(path: Path) -> list[dict]:
    """ipSAE output: whitespace table with chain1 chain2 ... max ... ipsae."""
    rows = []
    for line in path.read_text().splitlines():
        vals = line.split()
        if len(vals) > 6 and vals[4] == "max":
            try:
                score = float(vals[5])
            except ValueError:
                continue
            rows.append({"chain1": vals[0], "chain2": vals[1], "ipSAE": score})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--weights", type=Path, required=True, help="ESMFold2 weights dir")
    ap.add_argument("--target-fasta", type=Path, required=True)
    ap.add_argument("--target-msa", type=Path, required=True)
    ap.add_argument("--target-copies", type=int, default=1, choices=[1, 3])
    ap.add_argument("--binders", type=Path, required=True, help="JSON {name: sequence}")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--ipsae-script", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--loops", type=int, default=20)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--msa-depth", type=int, default=1024)
    ap.add_argument("--chunk-size", type=int, default=32)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--num-shards", type=int, default=1)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    import torch
    from Bio import SeqIO
    from Bio.PDB import MMCIFParser, PDBIO
    from Bio.SeqUtils import seq1
    from esm.models.esmfold2 import (
        ESMFold2InputBuilder,
        EsmFold2Model,
        MSA,
        ProteinInput,
        StructurePredictionInput,
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    target = read_fasta_single(args.target_fasta)
    binders: dict[str, str] = json.loads(args.binders.read_text())

    names = sorted(binders)
    if args.num_shards > 1:
        names = [n for i, n in enumerate(names) if i % args.num_shards == args.shard]
    if args.limit:
        names = names[: args.limit]
    todo = [n for n in names if not (args.out_dir / n / "result.json").exists()]
    log(f"target {len(target)} aa x{args.target_copies}; binders {len(names)}; todo {len(todo)}")
    if not todo:
        log("nothing to do")
        return 0

    target_chains, binder_chain = chain_ids(args.target_copies)
    log(f"target chains {target_chains}, binder chain {binder_chain}")

    msa_digest = sha256_file(args.target_msa)
    rows = list(SeqIO.parse(str(args.target_msa), "fasta"))
    msa = MSA.from_a3m(args.target_msa, remove_insertions=True)
    log(f"msa rows {len(rows)} sha256 {msa_digest[:16]}…")

    log("loading model")
    model = EsmFold2Model.from_pretrained(str(args.weights), device=args.device, esmc_precision="bf16").eval()
    if model.msa_encoder is None:
        raise SystemExit("model has no MSA encoder but protocol requires target MSA")
    model.set_chunk_size(args.chunk_size)

    builder = ESMFold2InputBuilder(ccd_cache=str(args.weights))

    summary_path = args.out_dir / "summary.json"
    for idx, name in enumerate(todo, 1):
        dest = args.out_dir / name
        dest.mkdir(parents=True, exist_ok=True)
        seq = binders[name]
        t0 = time.time()
        try:
            spec = StructurePredictionInput(
                sequences=[ProteinInput(id=c, sequence=target, msa=msa) for c in target_chains]
                + [ProteinInput(id=binder_chain, sequence=seq)]
            )
            random.seed(args.seed)
            np.random.seed(args.seed)
            torch.manual_seed(args.seed)
            if torch.cuda.is_available():
                torch.cuda.reset_peak_memory_stats()

            result = builder.fold(
                model,
                spec,
                num_loops=args.loops,
                num_sampling_steps=args.steps,
                num_diffusion_samples=1,
                seed=args.seed,
                msa_max_depth=args.msa_depth,
                complex_id=name,
            )

            cif = dest / "model.cif"
            cif.write_text(result.complex.to_mmcif())
            st = MMCIFParser(QUIET=True).get_structure(name, str(cif))
            seqmap = {c.id: "".join(seq1(r.resname) for r in c if "CA" in r) for c in st[0]}
            expected = {c: target for c in target_chains}
            expected[binder_chain] = seq
            for cid, want in expected.items():
                got = seqmap.get(cid)
                if got != want:
                    raise RuntimeError(f"chain {cid} sequence mismatch: {len(got or '')} vs {len(want)}")

            io = PDBIO()
            io.set_structure(st)
            io.save(str(dest / "model.pdb"))

            pae = result.pae.float().numpy().squeeze()
            plddt = result.plddt.float().numpy()
            if plddt.max() <= 1.01:
                plddt = plddt * 100
            np.savez_compressed(dest / "confidence-native.npz", pae_angstrom=pae, plddt=plddt)
            (dest / "confidence.json").write_text(json.dumps({"pae": pae.tolist()}))

            per_cutoff = {}
            for cutoff in (10, 15):
                table = dest / f"model_{cutoff}_{cutoff}.txt"
                with (dest / f"ipsae-{cutoff}.log").open("w") as fh:
                    subprocess.run(
                        [sys.executable, str(args.ipsae_script), str(dest / "confidence.json"),
                         str(dest / "model.pdb"), str(cutoff), str(cutoff)],
                        check=True, stdout=fh, stderr=subprocess.STDOUT,
                    )
                pairs = parse_ipsae_table(table)
                relevant = [p for p in pairs if binder_chain in (p["chain1"], p["chain2"])]
                per_cutoff[str(cutoff)] = {
                    "max": max((p["ipSAE"] for p in relevant), default=0.0),
                    "pairs": relevant,
                }

            rec = {
                "id": name,
                "length": len(seq),
                "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
                "target_copies": args.target_copies,
                "target_chains": target_chains,
                "binder_chain": binder_chain,
                "seed": args.seed,
                "samples": 1,
                "loops": args.loops,
                "sampling_steps": args.steps,
                "templates": False,
                "target_msa_rows": len(rows),
                "msa_sha256": msa_digest,
                "binder_msa": "query only",
                "ipSAE": {k: v["max"] for k, v in per_cutoff.items()},
                "ipSAE_pairs": {k: v["pairs"] for k, v in per_cutoff.items()},
                "global_ipTM": float(result.iptm) if result.iptm is not None else None,
                "global_pTM": float(result.ptm) if result.ptm is not None else None,
                "peak_gpu_gib": (torch.cuda.max_memory_allocated() / 2**30) if torch.cuda.is_available() else None,
                "gpu": torch.cuda.get_device_name() if torch.cuda.is_available() else "cpu",
                "seconds": round(time.time() - t0, 1),
                "status": "complete",
                "score_kind": "computational_proxy",
                "official_alignment": "documented protocol reproduced; weights/seed/ipSAE params unconfirmed",
            }
            (dest / "result.json").write_text(json.dumps(rec, indent=2) + "\n")
            log(f"{idx}/{len(todo)} {name} len={len(seq)} ipSAE10={rec['ipSAE']['10']:.4f} "
                f"ipSAE15={rec['ipSAE']['15']:.4f} ipTM={rec['global_ipTM']:.4f} {rec['seconds']}s")

        except Exception as exc:  # noqa: BLE001
            (dest / "error.json").write_text(json.dumps(
                {"id": name, "status": "failed", "error": str(exc),
                 "traceback": traceback.format_exc()}, indent=2) + "\n")
            log(f"{idx}/{len(todo)} {name} FAILED: {exc}")
            continue

        # Refresh a summary each iteration so partial progress is always inspectable.
        # With sharding, several processes share one out-dir, so each writes its own
        # summary; a shared file would be overwritten by whichever shard finished last.
        done = []
        for n in names:
            rp = args.out_dir / n / "result.json"
            if rp.exists():
                done.append(json.loads(rp.read_text()))
        suffix = f"-shard{args.shard}" if args.num_shards > 1 else ""
        (args.out_dir / f"summary{suffix}.json").write_text(json.dumps({
            "n_requested": len(names),
            "n_complete": len(done),
            "target_copies": args.target_copies,
            "seed": args.seed,
            "score_kind": "computational_proxy",
            "results": sorted(done, key=lambda r: -r["ipSAE"]["10"]),
        }, indent=2) + "\n")

    log(f"finished; complete={sum((args.out_dir/n/'result.json').exists() for n in names)}/{len(names)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
