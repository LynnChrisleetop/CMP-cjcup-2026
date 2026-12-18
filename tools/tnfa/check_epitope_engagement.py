#!/usr/bin/env python3
"""Check whether a predicted complex actually engages the epitope we designed for.

Why this matters
----------------
The top designs score far above real anti-TNF nanobodies on the same metric, which
raises the possibility that the score reflects an interface somewhere other than
the intended site, or a non-specific contact patch. This script reads the ESMFold2
prediction for a design, lists the target residues within contact distance of the
binder, and reports how much of the requested epitope is actually engaged.

A high ipSAE with zero overlap on the designed epitope would mean the score is not
measuring what we asked the generator to build.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def load(path: Path):
    if path.suffix.lower() == ".cif":
        return MMCIFParser(QUIET=True).get_structure(path.stem, str(path))[0]
    return PDBParser(QUIET=True).get_structure(path.stem, str(path))[0]


def heavy(residue):
    return [a.coord.astype(np.float64) for a in residue if a.element.strip().upper() != "H"]


def analyse(path: Path, cutoff: float):
    model = load(path)
    chains = {}
    for ch in model:
        res = [r for r in ch if is_aa(r, standard=True)]
        if res:
            chains[ch.id] = res
    if len(chains) < 2:
        return {"file": path.name, "error": f"only {len(chains)} protein chains"}

    # binder = shortest chain (VHH 100-150 vs target 157)
    lens = {c: len(r) for c, r in chains.items()}
    binder_id = min(lens, key=lambda c: lens[c])
    binder_xyz, binder_nums = [], []
    for r in chains[binder_id]:
        for x in heavy(r):
            binder_xyz.append(x)
            binder_nums.append(r.id[1])
    binder_xyz = np.array(binder_xyz)

    per_chain = {}
    for cid, residues in chains.items():
        if cid == binder_id:
            continue
        nums, xyz = [], []
        for r in residues:
            for x in heavy(r):
                xyz.append(x)
                nums.append(r.id[1])
        if not xyz:
            continue
        xyz = np.array(xyz)
        d = np.linalg.norm(binder_xyz[:, None, :] - xyz[None, :, :], axis=2)
        hit = np.nonzero((d < cutoff).any(axis=0))[0]
        per_chain[cid] = sorted({int(nums[i]) for i in hit})

    return {
        "file": path.name,
        "binder_chain": binder_id,
        "binder_len": lens[binder_id],
        "target_len": {c: lens[c] for c in chains if c != binder_id},
        "contacts_per_target_chain": {c: len(v) for c, v in per_chain.items()},
        "target_residues_contacted": per_chain,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="+", type=Path)
    ap.add_argument("--epitope", required=True, help="comma-separated target residue numbers")
    ap.add_argument("--cutoff", type=float, default=4.5)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    wanted = {int(x) for x in args.epitope.split(",")}
    rows = []
    for p in args.paths:
        try:
            r = analyse(p, args.cutoff)
        except Exception as exc:  # noqa: BLE001
            rows.append({"file": p.name, "error": str(exc)})
            continue
        if "error" in r:
            rows.append(r)
            continue
        touched = set()
        for v in r["target_residues_contacted"].values():
            touched |= set(v)
        hit = sorted(touched & wanted)
        r.update({
            "requested_epitope": sorted(wanted),
            "requested_contacted": hit,
            "n_requested_contacted": len(hit),
            "fraction_of_requested": round(len(hit) / len(wanted), 3),
            "total_target_residues_contacted": len(touched),
            "off_epitope_contacts": len(touched - wanted),
        })
        rows.append(r)

    print(f"{'file':<44} {'req':>7} {'frac':>6} {'total':>6} {'off':>5}")
    for r in rows:
        if "error" in r:
            print(f"{r['file']:<44} ERROR {r['error'][:40]}")
            continue
        print(f"{r['file']:<44} {r['n_requested_contacted']:>3}/{len(wanted):<3} "
              f"{r['fraction_of_requested']:>6.2f} {r['total_target_residues_contacted']:>6} "
              f"{r['off_epitope_contacts']:>5}")
    ok = [r for r in rows if "error" not in r]
    if ok:
        print(f"\nmean fraction of designed epitope engaged: "
              f"{np.mean([r['fraction_of_requested'] for r in ok]):.2f}")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rows, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
