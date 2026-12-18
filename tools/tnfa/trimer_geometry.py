#!/usr/bin/env python3
"""Measure what the predicted trimer-context complex actually looks like.

The 3-copy control (H11 x Arc in a 3-copy Arc context) scored 0.7779, so the
multi-copy context does not itself destroy signal. That means the near-zero trimer
scores of our TNF designs are not a scorer floor effect and need a geometric
explanation.

For each trimer prediction this reports:
  * whether the three target chains actually assemble (inter-subunit contacts),
  * the minimum distance from the binder to any target chain,
  * how many binder residues are within contact distance of the target,
  * which target residues are contacted.

A binder placed away from the target means "no interface predicted". A binder
touching the target but at a different site means a real but unintended interface,
whose low ipSAE comes from poor confidence rather than absence of contact.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def load(path: Path):
    if path.suffix.lower() == ".cif":
        return MMCIFParser(QUIET=True).get_structure(path.stem, str(path))[0]
    return PDBParser(QUIET=True).get_structure(path.stem, str(path))[0]


def coords(residues):
    xyz, ids = [], []
    for r in residues:
        for a in r:
            if a.element.strip().upper() != "H":
                xyz.append(a.coord.astype(np.float64))
                ids.append(r.id[1])
    return np.array(xyz), np.array(ids)


def analyse(path: Path, cutoff: float) -> dict:
    model = load(path)
    chains = {}
    for ch in model:
        res = [r for r in ch if is_aa(r, standard=True)]
        if res:
            chains[ch.id] = res
    if len(chains) < 2:
        return {"file": path.name, "error": f"{len(chains)} protein chains"}

    lens = {c: len(r) for c, r in chains.items()}
    binder = min(lens, key=lambda c: lens[c])
    bxyz, _ = coords(chains[binder])

    out = {"file": path.name, "binder_chain": binder, "binder_len": lens[binder],
           "chains": {c: lens[c] for c in chains}, "per_target": {}}

    min_d = {}
    for cid, res in chains.items():
        if cid == binder:
            continue
        txyz, _ = coords(res)
        d = np.linalg.norm(bxyz[:, None, :] - txyz[None, :, :], axis=2)
        min_d[cid] = float(d.min())
        out["per_target"][cid] = {"min_dist": round(float(d.min()), 2)}
    out["overall_min_dist"] = round(min(min_d.values()), 2)

    # does the binder touch any target chain (min heavy-atom distance < 4.5)?
    touching = [c for c, v in min_d.items() if v < 4.5]
    out["touching_target_chains"] = touching

    # binder residues in contact
    n_binder_contact = 0
    contacted_target_res = {}
    for cid, res in chains.items():
        if cid == binder:
            continue
        txyz, tids = coords(res)
        d = np.linalg.norm(bxyz[:, None, :] - txyz[None, :, :], axis=2)
        hit_b = np.nonzero((d < cutoff).any(axis=1))[0]
        if len(hit_b):
            n_binder_contact += len(hit_b)
            hit_t = np.nonzero((d < cutoff).any(axis=0))[0]
            contacted_target_res[cid] = sorted({int(tids[i]) for i in hit_t})
    out["binder_residues_in_contact"] = int(n_binder_contact)
    out["contacted_target_residues"] = contacted_target_res

    # inter-subunit assembly: target chains must contact each other
    tgt = [c for c in chains if c != binder]
    inter = {}
    for i in range(len(tgt)):
        for j in range(i + 1, len(tgt)):
            a, _ = coords(chains[tgt[i]])
            b, _ = coords(chains[tgt[j]])
            dd = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min()
            inter[f"{tgt[i]}-{tgt[j]}"] = round(float(dd), 2)
    out["target_subunit_min_dist"] = inter
    out["assembled"] = all(v < 4.5 for v in inter.values()) if inter else None
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="+", type=Path)
    ap.add_argument("--cutoff", type=float, default=4.5)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    rows = []
    for p in args.paths:
        try:
            rows.append(analyse(p, args.cutoff))
        except Exception as exc:  # noqa: BLE001
            rows.append({"file": str(p), "error": str(exc)})

    print(f"{'file':<30} {'minD':>6} {'binder.contact':>14} {'assembled':>9}  target-subunit dists")
    for r in rows:
        if "error" in r:
            print(f"{Path(r['file']).parent.name:<30} ERROR {r['error'][:40]}")
            continue
        name = Path(r["file"]).parent.name[:29]
        print(f"{name:<30} {r['overall_min_dist']:>6.2f} {r['binder_residues_in_contact']:>14} "
              f"{str(r['assembled']):>9}  {r['target_subunit_min_dist']}")

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rows, indent=2) + "\n")
        print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
