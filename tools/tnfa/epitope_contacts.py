#!/usr/bin/env python3
"""Check whether a BoltzGen model actually contacts the requested epitope.

`binding` in the design spec is a request, not a guarantee. If the designs ignore
it, the correct conclusion is "the spec/tool is not doing what we asked" and the
epitope list needs rethinking — very different from "the designs are on-target but
the scorer disagrees". This script answers that question directly by listing the
target residues within contact distance of the designed chain.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def contacts(cif: Path, cutoff: float = 4.5):
    st = MMCIFParser(QUIET=True).get_structure(cif.stem, str(cif))[0]
    chains = {}
    for ch in st:
        res = [r for r in ch if is_aa(r, standard=True)]
        if res:
            chains[ch.id] = ch
    design_id = min(chains, key=lambda c: sum(1 for _ in chains[c]))
    d_atoms, d_res = [], []
    for res in chains[design_id]:
        if not is_aa(res, standard=True):
            continue
        for a in res:
            if a.element.strip().upper() != "H":
                d_atoms.append(a.coord)
                d_res.append(res.id[1])
    d_atoms = np.array(d_atoms)

    per_chain = {}
    for cid, ch in chains.items():
        if cid == design_id:
            continue
        nums, xyz = [], []
        for res in ch:
            if not is_aa(res, standard=True):
                continue
            for a in res:
                if a.element.strip().upper() != "H":
                    xyz.append(a.coord)
                    nums.append(res.id[1])
        if not xyz:
            continue
        xyz = np.array(xyz)
        d = np.linalg.norm(d_atoms[:, None, :] - xyz[None, :, :], axis=2)
        hit = np.nonzero((d < cutoff).any(axis=0))[0]
        per_chain[cid] = sorted({nums[i] for i in hit})
    return design_id, per_chain


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cifs", nargs="+", type=Path)
    ap.add_argument("--epitope", required=True, help="comma-separated residue numbers that were requested")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    wanted = {int(x) for x in args.epitope.split(",")}
    rows = []
    for cif in args.cifs:
        design_id, per_chain = contacts(cif)
        touched = set()
        for cid, nums in per_chain.items():
            touched |= set(nums)
        hit = sorted(touched & wanted)
        rows.append({
            "file": cif.name,
            "design_chain": design_id,
            "contacts_per_target_chain": {k: len(v) for k, v in per_chain.items()},
            "n_requested": len(wanted),
            "n_requested_contacted": len(hit),
            "fraction_of_requested": round(len(hit) / len(wanted), 3),
            "requested_contacted": hit,
            "total_target_residues_contacted": len(touched),
            "off_target_contacts": len(touched - wanted),
        })

    rows.sort(key=lambda r: -r["fraction_of_requested"])
    print(f"{'file':<26} {'req_hit':>8} {'frac':>6} {'total':>6} {'off':>5}  chains")
    for r in rows:
        print(f"{r['file']:<26} {r['n_requested_contacted']:>4}/{r['n_requested']:<3} "
              f"{r['fraction_of_requested']:>6.2f} {r['total_target_residues_contacted']:>6} "
              f"{r['off_target_contacts']:>5}  {r['contacts_per_target_chain']}")
    if rows:
        f = np.mean([r["fraction_of_requested"] for r in rows])
        print(f"\nmean fraction of requested residues actually contacted: {f:.2f}")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rows, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
