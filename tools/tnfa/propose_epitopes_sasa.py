#!/usr/bin/env python3
"""Propose TNF-alpha epitopes using real solvent accessibility.

Why this replaces the CA-neighbour proxy
----------------------------------------
The first pass picked "inter-subunit interface residues" as the groove epitope.
Those residues are packed against a neighbouring subunit, so many are buried and
a binder cannot reach them. Designing against an unreachable epitope yields
binders that never engage, which is consistent with the first BoltzGen batch
scoring ipSAE 0.

This version computes per-residue SASA by Shrake-Rupley with **full occlusion**:
every atom is shielded by all other heavy atoms in the assembly, including the
rest of its own subunit. Omitting self-occlusion makes every residue look
solvent-exposed and is the bug that produced a nonsense 1.92 mean relative SASA
on the first attempt, so a sanity check on the accessibility distribution is
built in and the script refuses to emit epitopes if the numbers look impossible.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
DEFAULT_PDB = ROOT / "targets/TNFA/prepared/2026-11-28/TNFA_trimer.pdb"

RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90,
         "F": 1.47, "CL": 1.75}
# Tien et al. 2013 theoretical max ASA (A^2)
MAX_ASA = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225, "E": 223,
           "G": 104, "H": 224, "I": 197, "L": 201, "K": 236, "M": 224, "F": 240,
           "P": 159, "S": 155, "W": 285, "T": 172, "Y": 263, "V": 174}
PROBE = 1.4


def fibonacci_sphere(n: int) -> np.ndarray:
    i = np.arange(n, dtype=np.float64) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi),
                     np.sin(theta) * np.sin(phi),
                     np.cos(phi)], axis=1)


def collect(model):
    """Flatten every heavy atom in the assembly into arrays."""
    coords, radii, owner = [], [], []
    for chain in model:
        for res in chain:
            if not is_aa(res, standard=True):
                continue
            for atom in res:
                el = atom.element.strip().upper()
                if el == "H":
                    continue
                coords.append(atom.coord.astype(np.float64))
                radii.append(RADII.get(el, 1.70))
                owner.append((chain.id, res.id[1], res.get_resname()))
    return np.array(coords), np.array(radii), owner


def residue_sasa(coords, radii, owner, chain_id: str, n_points: int = 96) -> dict[int, float]:
    sphere = fibonacci_sphere(n_points)
    per_res: dict[int, float] = {}
    rmax = float(radii.max())
    for idx, (cid, resnum, resname) in enumerate(owner):
        if cid != chain_id:
            continue
        x, r = coords[idx], radii[idx]
        # only atoms that could possibly bury this one
        d0 = np.linalg.norm(coords - x, axis=1)
        near = np.nonzero(d0 < (r + rmax + 2 * PROBE + 0.5))[0]
        near = near[near != idx]
        pts = x + (r + PROBE) * sphere
        accessible = np.ones(len(pts), dtype=bool)
        if len(near):
            d = np.linalg.norm(pts[:, None, :] - coords[near][None, :, :], axis=2)
            accessible &= ~(d < (radii[near] + PROBE)[None, :]).any(axis=1)
        area = accessible.sum() / len(pts) * 4 * np.pi * (r + PROBE) ** 2
        per_res[resnum] = per_res.get(resnum, 0.0) + area
    return {n: a / MAX_ASA.get(next(o[2] for o in owner if o[0] == chain_id and o[1] == n), 200.0)
            for n, a in per_res.items()}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, default=DEFAULT_PDB)
    ap.add_argument("--out", type=Path, default=ROOT / "runs/TNFA/epitopes-20261128/epitopes_sasa.json")
    ap.add_argument("--contact", type=float, default=5.0)
    ap.add_argument("--min_rsa", type=float, default=0.25)
    ap.add_argument("--points", type=int, default=96)
    args = ap.parse_args()

    model = PDBParser(QUIET=True).get_structure("t", str(args.pdb))[0]
    ids = [c.id for c in model if any(is_aa(r, standard=True) for r in c)]
    if len(ids) != 3:
        raise SystemExit(f"expected 3 chains, got {ids}")
    ref = ids[0]

    coords, radii, owner = collect(model)
    rsa = residue_sasa(coords, radii, owner, ref, args.points)

    vals = np.array([v for v in rsa.values() if np.isfinite(v)])
    mean_rsa = float(vals.mean())
    print(f"chain {ref}: {len(rsa)} residues, mean relative SASA = {mean_rsa:.3f}")
    print(f"  rsa quantiles: "
          f"min={vals.min():.3f} p25={np.quantile(vals,0.25):.3f} "
          f"median={np.median(vals):.3f} p75={np.quantile(vals,0.75):.3f} max={vals.max():.3f}")
    # A globular protein sits near 0.4-0.5 mean relative SASA; anything far above
    # that means occlusion is missing again, so refuse rather than emit nonsense.
    if not 0.15 <= mean_rsa <= 0.75:
        raise SystemExit(f"FATAL: mean relative SASA {mean_rsa:.3f} is not physical; "
                         "occlusion is probably incomplete")
    if vals.max() > 1.6:
        raise SystemExit(f"FATAL: max relative SASA {vals.max():.3f} exceeds physical range")

    # interface contacts from heavy atoms
    neigh = [i for i, o in enumerate(owner) if o[0] != ref]
    iface = {}
    for idx, (cid, resnum, _) in enumerate(owner):
        if cid != ref:
            continue
        d = np.linalg.norm(coords[neigh] - coords[idx], axis=1)
        iface[resnum] = iface.get(resnum, 0) + int((d < args.contact).sum())

    rows = [{"resnum": n, "rsa": round(float(r), 3), "interface_contacts": iface.get(n, 0)}
            for n, r in sorted(rsa.items())]

    exposed = [r["resnum"] for r in rows if r["rsa"] >= args.min_rsa]
    rim = [r["resnum"] for r in rows if r["rsa"] >= 0.15 and r["interface_contacts"] > 0]
    print(f"exposed (rsa>={args.min_rsa}): {len(exposed)}")
    print(f"reachable interface rim: {len(rim)}")

    def groups(nums, gap=2, min_len=5):
        out, cur = [], []
        for n in sorted(nums):
            if not cur or n - cur[-1] <= gap:
                cur.append(n)
            else:
                out.append(cur)
                cur = [n]
        if cur:
            out.append(cur)
        return [g for g in out if len(g) >= min_len]

    epitopes = []
    face = sorted(groups(exposed, gap=2, min_len=5), key=len, reverse=True)
    used: set[int] = set()
    k = 0
    for g in face:
        if len(set(g) & used) > 0.5 * len(g):
            continue
        used |= set(g)
        k += 1
        epitopes.append({
            "name": f"face-{k}", "style": "exposed_single_subunit", "chain": ref,
            "residues": g, "n_residues": len(g),
            "mean_rsa": round(float(np.mean([rsa[r] for r in g])), 3),
            "rationale": "contiguous genuinely solvent-exposed patch on one subunit",
        })
        if k >= 4:
            break

    for k, g in enumerate(sorted(groups(rim, gap=2, min_len=4), key=len, reverse=True)[:2], 1):
        epitopes.append({
            "name": f"rim-{k}", "style": "reachable_interface_rim", "chain": ref,
            "residues": g, "n_residues": len(g),
            "mean_rsa": round(float(np.mean([rsa[r] for r in g])), 3),
            "rationale": "exposed residues that also touch a neighbouring subunit: the "
                         "reachable edge of the subunit cleft, not its buried core",
        })

    for e in epitopes:
        e["uniprot_indices"] = [r + 76 for r in e["residues"]]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "source_pdb": str(args.pdb),
        "method": "Shrake-Rupley SASA, full occlusion including own subunit",
        "probe_radius_A": PROBE,
        "n_sphere_points": args.points,
        "mean_relative_sasa": round(mean_rsa, 3),
        "min_rsa": args.min_rsa,
        "chain": ref,
        "per_residue": rows,
        "exposed_residues": exposed,
        "rim_residues": rim,
        "epitopes": epitopes,
    }, indent=2) + "\n")

    print()
    for e in epitopes:
        print(f"{e['name']:<8} {e['style']:<28} n={e['n_residues']:<3} "
              f"mean_rsa={e['mean_rsa']:<6} {e['residues']}")
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
