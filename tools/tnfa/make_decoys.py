#!/usr/bin/env python3
"""Build decoy targets for a specificity control.

The concern this addresses
--------------------------
Our best designs score 0.31-0.52, well above the 0.00-0.12 range observed for real
anti-TNF nanobodies under the same protocol. One way that could happen without the
designs being good is a *non-specific* interface: if a binder forms a confident
interface against almost any protein, then its TNF score says nothing.

The test is to score the same binders against unrelated proteins. A specific binder
should collapse to ~0; a promiscuous one will keep scoring.

Decoys chosen so they cannot be confused with TNF-alpha:
  * Arc N-lobe (67 aa, PDB 8QF4 chain A) - the natural target of our scaffold, so a
    binder tuned only to "some protein" would still hit it;
  * a second, larger unrelated target from the project's own target set if present.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
OUT = ROOT / "runs/TNFA/controls"


def read_fasta_single(path: Path) -> str:
    chunks, started = [], False
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            started = True
            continue
        if started:
            chunks.append(line.strip())
    return "".join(chunks).upper()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, default=OUT)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    decoys = {}

    # Arc N-lobe from the positive-control run
    arc = ROOT / "runs/TNFA/positive-control-20261128/target.fasta"
    if arc.exists():
        decoys["arc"] = read_fasta_single(arc)

    # A second unrelated target from the competition's own target inputs, used only
    # as a decoy here. Any target that is not TNF-alpha works; IL-7Ralpha is chosen
    # because it is a well-formed single-chain ectodomain already in the project.
    for name, rel in (("il7ra", "targets/IL7RA/official_human.fasta"),):
        p = ROOT / rel
        if p.exists():
            seq = read_fasta_single(p)
            if seq:
                decoys[name] = seq

    if not decoys:
        raise SystemExit("no decoy sequences found")

    for name, seq in decoys.items():
        fasta = args.out_dir / f"decoy_{name}.fasta"
        fasta.write_text(f">decoy_{name}\n{seq}\n")
        print(f"  decoy_{name}: {len(seq)} aa  (TNF-alpha is 157 aa)")

    (args.out_dir / "decoys.json").write_text(json.dumps(
        {"purpose": "specificity control: binders must NOT score against these",
         "decoys": {k: {"length": len(v), "sequence": v} for k, v in decoys.items()}},
        indent=2) + "\n")
    print(f"\nwrote {args.out_dir/'decoys.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
