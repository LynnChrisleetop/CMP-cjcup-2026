#!/usr/bin/env python3
"""Pick real, experimentally determined anti-TNF VHH/antibody chains as controls.

We need to know whether the trimer context of the ESMFold2 evaluation can
recognise a genuine TNF binder at all. Our designs collapse to ~0 in trimer
context while scoring 0.3-0.5 in monomer context, and the preregistered ranking
key is min(monomer, trimer). If real binders also collapse in trimer context,
the min() key is measuring the scorer's difficulty rather than the designs, and
using it to rank would throw away every good candidate.

This selects single-domain (VHH-like) chains of 100-150 aa from the local
anti-TNF reference set built from PDB structures, keeping the ones whose CDRs are
most distinct from each other so several independent controls can be scored.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
REF = ROOT / "references/novelty_db/TNFA_VHH/local_reference_cdrs.json"
OUT = ROOT / "runs/TNFA/controls"


def cdr_identity(a: dict, b: dict) -> float:
    vals = []
    for k in ("cdr1", "cdr2", "cdr3"):
        x, y = a.get(k) or "", b.get(k) or ""
        n = min(len(x), len(y))
        if n:
            vals.append(sum(1 for p, q in zip(x, y) if p == q) / n)
    return sum(vals) / len(vals) if vals else 1.0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-controls", type=int, default=3)
    ap.add_argument("--out", type=Path, default=OUT / "tnf_control_binders.json")
    args = ap.parse_args()

    refs = json.loads(REF.read_text())
    # single domain only: the competition molecule type, and the only thing that
    # can be compared fairly against our designs
    cands = [r for r in refs if 100 <= len(r["full"]) <= 150 and r["full"].count("C") >= 2]
    print(f"single-domain chains in reference set: {len(cands)}")

    # prefer well-formed VHH: starts near a framework, ends with WGQG-like motif
    def score(r: dict) -> tuple[int, int]:
        tail = r["full"][-15:]
        has_wgqg = int(any(m in tail for m in ("WGQG", "WGKG", "RGQG")))
        return (has_wgqg, len(r["full"]))
    cands.sort(key=score, reverse=True)

    chosen: list[dict] = []
    for r in cands:
        if all(cdr_identity(r, c) < 0.80 for c in chosen):
            chosen.append(r)
        if len(chosen) >= args.max_controls:
            break

    payload = {
        "source": str(REF),
        "purpose": "calibrate whether the ESMFold2 trimer context recognises real TNF binders",
        "note": ("These are real, experimentally determined anti-TNF immunoglobulin chains taken "
                 "from PDB entries. They are controls only: never submitted, never used as design "
                 "parents, never counted as our designs."),
        "controls": [
            {"id": f"ctrl_{r['chain_id']}", "sequence": r["full"], "length": len(r["full"]),
             "cdr1": r["cdr1"], "cdr2": r["cdr2"], "cdr3": r["cdr3"]}
            for r in chosen
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nchosen {len(chosen)} controls:")
    for c in payload["controls"]:
        print(f"  {c['id']:<24} len={c['length']}  CDR3={c['cdr3']}")
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
