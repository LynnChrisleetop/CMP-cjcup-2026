#!/usr/bin/env python3
"""Buried surface area between the designed VHH and the target in a BoltzGen model.

This separates two very different failures that both show up as ipSAE = 0:

  * the generator never built an interface (BSA ~ 0) — a generation problem, fix
    the epitope or the tool;
  * the generator did build an interface but the official scorer does not
    reproduce it — a model-disagreement problem, fix the selection or switch tools.

BSA is computed with the same Shrake-Rupley implementation used for epitope
selection: SASA(partner alone) + SASA(target alone) - SASA(complex).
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

RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90, "F": 1.47, "CL": 1.75}
PROBE = 1.4


def fib(n: int) -> np.ndarray:
    i = np.arange(n, dtype=np.float64) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def atoms(structure, keep: set[str] | None = None):
    xyz, rad = [], []
    for chain in structure:
        if keep is not None and chain.id not in keep:
            continue
        for res in chain:
            if not is_aa(res, standard=True):
                continue
            for a in res:
                if a.element.strip().upper() == "H":
                    continue
                xyz.append(a.coord.astype(np.float64))
                rad.append(RADII.get(a.element.strip().upper(), 1.70))
    return np.array(xyz), np.array(rad)


def total_sasa(xyz, rad, sphere) -> float:
    if len(xyz) == 0:
        return 0.0
    total = 0.0
    rmax = float(rad.max())
    for i in range(len(xyz)):
        d0 = np.linalg.norm(xyz - xyz[i], axis=1)
        near = np.nonzero(d0 < (rad[i] + rmax + 2 * PROBE + 0.5))[0]
        near = near[near != i]
        pts = xyz[i] + (rad[i] + PROBE) * sphere
        acc = np.ones(len(pts), dtype=bool)
        if len(near):
            d = np.linalg.norm(pts[:, None, :] - xyz[near][None, :, :], axis=2)
            acc &= ~(d < (rad[near] + PROBE)[None, :]).any(axis=1)
        total += acc.sum() / len(pts) * 4 * np.pi * (rad[i] + PROBE) ** 2
    return total


def read_any(path: Path):
    if path.suffix.lower() == ".cif":
        return MMCIFParser(QUIET=True).get_structure(path.stem, str(path))[0]
    return PDBParser(QUIET=True).get_structure(path.stem, str(path))[0]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="+", type=Path)
    ap.add_argument("--designer-chain", default="A")
    ap.add_argument("--points", type=int, default=64)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    sphere = fib(args.points)
    rows = []
    for p in args.paths:
        try:
            m = read_any(p)
        except Exception as exc:  # noqa: BLE001
            rows.append({"file": p.name, "error": str(exc)})
            continue
        chains = {}
        for ch in m:
            res = [r for r in ch if is_aa(r, standard=True)]
            if res:
                chains[ch.id] = "".join(seq1(r.resname) for r in res)
        # designer = shortest chain (VHH 100-150 vs target 152)
        if args.designer_chain in chains and len(chains[args.designer_chain]) <= 150:
            design_id = args.designer_chain
        else:
            design_id = min(chains, key=lambda c: len(chains[c]))

        xa, ra = atoms(m, {design_id})
        xb, rb = atoms(m, set(chains) - {design_id})
        xall = np.vstack([xa, xb]) if len(xa) and len(xb) else xa
        rall = np.concatenate([ra, rb])
        s_complex = total_sasa(xall, rall, sphere)
        s_a = total_sasa(xa, ra, sphere)
        s_b = total_sasa(xb, rb, sphere)
        bsa = (s_a + s_b - s_complex) / 2.0     # interface area, one side
        rows.append({
            "file": p.name,
            "design_chain": design_id,
            "design_len": len(chains[design_id]),
            "n_target_chains": len(chains) - 1,
            "bsa_A2_per_side": round(bsa, 1),
            "verdict": ("interface_present" if bsa > 400 else
                        "marginal" if bsa > 150 else "no_interface"),
        })

    rows.sort(key=lambda r: -r.get("bsa_A2_per_side", -1))
    print(f"{'file':<40} {'design':>6} {'targets':>7} {'BSA(A^2)':>10}  verdict")
    for r in rows:
        if "error" in r:
            print(f"{r['file']:<40} ERROR {r['error'][:40]}")
            continue
        print(f"{r['file']:<40} {r['design_len']:>6} {r['n_target_chains']:>7} "
              f"{r['bsa_A2_per_side']:>10.1f}  {r['verdict']}")
    counts = {}
    for r in rows:
        counts[r.get("verdict", "error")] = counts.get(r.get("verdict", "error"), 0) + 1
    print(f"\nsummary: {counts}")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rows, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
