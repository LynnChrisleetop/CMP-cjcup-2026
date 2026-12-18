#!/usr/bin/env python3
"""Propose epitope residue sets on the TNF-alpha trimer for VHH design.

Everything is derived from the deposited 1TNF coordinates we already curated —
no residue numbers are assumed from literature. Two quantities are computed per
residue, both from CA coordinates as a documented proxy for the full-atom
calculation:

  exposure  : low number of CA neighbours => the side chain points into solvent
  interface : number of CA neighbours contributed by a DIFFERENT subunit

From those, three epitope styles are proposed, because the competition ranks on
predicted interface confidence and then on measured KD, and different styles
trade entry-ticket score against biological plausibility:

  groove      : inter-subunit cleft residues (the receptor-binding region theme).
                Most likely to give a real, tight binder.
  surface_a/b : exposed patches centred on a single subunit. Easier to satisfy,
                more design diversity, lower biological relevance.

Output is a JSON list of candidate epitopes, each with the residue numbers in the
PDB's own 1..157 target numbering, so it can be pasted into a BoltzGen spec.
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


def load_ca(path: Path) -> dict[str, list[tuple[int, np.ndarray]]]:
    st = PDBParser(QUIET=True).get_structure("t", str(path))
    chains = {}
    for chain in st[0]:
        rows = []
        for res in chain:
            if is_aa(res, standard=True) and "CA" in res:
                rows.append((res.id[1], res["CA"].coord.astype(np.float64)))
        if rows:
            chains[chain.id] = rows
    return chains


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, default=DEFAULT_PDB)
    ap.add_argument("--contact", type=float, default=8.0, help="CA-CA contact radius (A)")
    ap.add_argument("--out", type=Path, default=ROOT / "runs/TNFA/epitopes-20261128/epitopes.json")
    args = ap.parse_args()

    chains = load_ca(args.pdb)
    ids = sorted(chains)
    if len(ids) != 3:
        raise SystemExit(f"expected 3 target chains, found {ids}")

    # per residue: exposure and cross-chain contact, evaluated on chain A's numbering
    # (the three subunits are equivalent, so A is representative)
    ref = "A"
    ref_rows = chains[ref]
    coords = {c: np.array([x for _, x in chains[c]]) for c in ids}
    resnum = {c: [n for n, _ in chains[c]] for c in ids}

    stats = []
    for i, (n, x) in enumerate(ref_rows):
        total = 0
        cross = 0
        for c in ids:
            d = np.linalg.norm(coords[c] - x, axis=1)
            close = int((d < args.contact).sum())
            total += close
            if c != ref:
                cross += close
        stats.append({"resnum": n, "total": total, "cross": cross})

    # exposure: few total neighbours. Interface: several cross-subunit neighbours.
    # Thresholds are quantile-based rather than absolute, so they adapt to the
    # actual packing of this experimental structure instead of a guessed constant.
    totals = np.array([s["total"] for s in stats])
    exp_cut = float(np.quantile(totals, 0.40))
    for s in stats:
        s["exposed"] = s["total"] <= exp_cut
        s["at_interface"] = s["cross"] >= 3

    print(f"CA-neighbour counts within {args.contact} A: "
          f"min={totals.min():.0f} median={np.median(totals):.0f} max={totals.max():.0f} "
          f"exposure_cutoff={exp_cut:.0f}")
    print(f"cross-subunit neighbour counts: "
          f"max={max(s['cross'] for s in stats)} "
          f"n_with_>=3={sum(1 for s in stats if s['cross'] >= 3)}")

    groove = sorted(s["resnum"] for s in stats if s["at_interface"])
    surf = sorted(s["resnum"] for s in stats if s["exposed"] and not s["at_interface"])

    def contiguous_groups(nums: list[int], gap: int = 2) -> list[list[int]]:
        out, cur = [], []
        for n in nums:
            if not cur or n - cur[-1] <= gap:
                cur.append(n)
            else:
                out.append(cur)
                cur = [n]
        if cur:
            out.append(cur)
        return [g for g in out if len(g) >= 4]

    epitopes = []

    groove_groups = contiguous_groups(groove)
    groove_groups.sort(key=len, reverse=True)
    for k, g in enumerate(groove_groups[:2]):
        epitopes.append({
            "name": f"groove_{k+1}",
            "style": "inter_subunit_groove",
            "chain": ref,
            "residues": g,
            "n_residues": len(g),
            "rationale": "residues whose CA is within contact distance of a neighbouring "
                         "subunit; the receptor-binding cleft theme",
        })

    surf_groups = contiguous_groups(surf, gap=3)
    surf_groups.sort(key=len, reverse=True)
    used: set[int] = set()
    picked = 0
    for g in surf_groups:
        overlap = len(set(g) & used)
        if overlap > 0.5 * len(g):
            continue
        used |= set(g)
        picked += 1
        epitopes.append({
            "name": f"surface_{picked}",
            "style": "single_subunit_surface",
            "chain": ref,
            "residues": g,
            "n_residues": len(g),
            "rationale": "solvent-exposed patch on one subunit, away from subunit contacts",
        })
        if picked >= 3:
            break

    for e in epitopes:
        e["pdb_residue_numbers"] = e["residues"]
        e["uniprot_indices"] = [r + 76 for r in e["residues"]]

    out = {
        "source_pdb": str(args.pdb),
        "chains": ids,
        "contact_radius_A": args.contact,
        "method": "CA-neighbour proxy; not a full-atom SASA calculation",
        "n_residues_chain_A": len(ref_rows),
        "interface_residues_chain_A": groove,
        "exposed_residues_chain_A": surf,
        "epitopes": epitopes,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")

    print(f"chain A residues: {len(ref_rows)}")
    print(f"interface residues (chain A): {len(groove)}")
    print(f"exposed non-interface residues: {len(surf)}")
    print()
    for e in epitopes:
        print(f"{e['name']:<12} {e['style']:<26} n={e['n_residues']:<3} residues={e['residues']}")
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
