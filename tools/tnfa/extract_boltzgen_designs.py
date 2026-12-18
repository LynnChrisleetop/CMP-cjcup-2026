#!/usr/bin/env python3
"""Extract designed VHH sequences from a BoltzGen run directory.

BoltzGen writes several stages:
    intermediate_designs/                  diffusion backbones (sequence present)
    intermediate_designs_inverse_folded/   sequences redesigned by the inverse folder
    final_ranked_designs/                  survivors after the pipeline's own filters

The inverse-folded / final stages are what we want, because the sequence that an
external scorer sees must be the one BoltzGen finally proposes, not the raw
diffusion proposal. The script prefers the most downstream stage available, so it
can be re-run on a partial run without producing duplicates.

The designed chain is identified by its framework, not by position or assumed
chain id: the first 26 residues of the scaffold (FR1) must be present. That is
also a cheap integrity check that the framework survived diffusion and inverse
folding.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
STAGES = ("final_ranked_designs", "intermediate_designs_inverse_folded", "intermediate_designs")


def read_structure(path: Path) -> dict[str, str]:
    st = MMCIFParser(QUIET=True).get_structure(path.stem, str(path))
    out = {}
    for chain in st[0]:
        residues = [r for r in chain if is_aa(r, standard=True)]
        if residues:
            out[chain.id] = "".join(seq1(r.resname) for r in residues)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", type=Path, help="a BoltzGen output directory")
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--out", type=Path, required=True, help="binders JSON destination")
    ap.add_argument("--manifest", type=Path, default=None)
    args = ap.parse_args()

    tmpl = json.loads(args.template.read_text())
    fr1 = tmpl["sequence"][: tmpl["cdrs"]["CDR1"]["linear_range"][0] - 1]
    fr4 = tmpl["sequence"][tmpl["cdrs"]["CDR3"]["linear_range"][1]:]
    target_seq = None

    stage = next((s for s in STAGES if (args.run_dir / s).is_dir() and any((args.run_dir / s).glob("*.cif"))), None)
    if stage is None:
        raise SystemExit(f"no populated stage under {args.run_dir}")

    files = sorted((args.run_dir / stage).glob("*.cif"))
    print(f"stage: {stage}  files: {len(files)}")

    binders: dict[str, str] = {}
    records = []
    skipped = []
    for f in files:
        try:
            chains = read_structure(f)
        except Exception as exc:  # noqa: BLE001
            skipped.append({"file": f.name, "reason": f"parse_error: {exc}"})
            continue

        design = [(cid, seq) for cid, seq in chains.items()
                  if seq.startswith(fr1) and seq.endswith(fr4) and 100 <= len(seq) <= 150]
        if len(design) != 1:
            skipped.append({"file": f.name, "reason": f"framework_match_count={len(design)}",
                            "chains": {c: len(s) for c, s in chains.items()}})
            continue

        cid, seq = design[0]
        target_seq = target_seq or next((s for c, s in chains.items() if c != cid), None)
        name = f"{args.run_dir.name}__{f.stem}"
        binders[name] = seq
        records.append({
            "name": name,
            "run_dir": str(args.run_dir),
            "stage": stage,
            "source_file": str(f),
            "design_chain": cid,
            "length": len(seq),
            "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
            "sequence": seq,
            "n_chains_in_file": len(chains),
        })

    # cross-file exact duplicates
    seen: dict[str, str] = {}
    for r in records:
        if r["sequence_sha256"] in seen:
            r["duplicate_of"] = seen[r["sequence_sha256"]]
        else:
            seen[r["sequence_sha256"]] = r["name"]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(binders, indent=2) + "\n")

    manifest = {
        "run_dir": str(args.run_dir),
        "stage": stage,
        "n_files": len(files),
        "n_extracted": len(records),
        "n_unique_sequences": len(seen),
        "n_skipped": len(skipped),
        "skipped": skipped,
        "target_sequence_length": len(target_seq) if target_seq else None,
        "records": records,
    }
    if args.manifest:
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        args.manifest.write_text(json.dumps(manifest, indent=2) + "\n")

    print(f"extracted {len(records)} designs, {len(seen)} unique, skipped {len(skipped)}")
    for r in records[:5]:
        print(f"  {r['name']:<40} chain={r['design_chain']} len={r['length']}")
    if skipped:
        print(f"  skipped reasons: {[s['reason'] for s in skipped[:3]]}")
    print(f"wrote {args.out}")
    return 0 if records else 1


if __name__ == "__main__":
    sys.exit(main())
