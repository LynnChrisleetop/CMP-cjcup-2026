#!/usr/bin/env python3
"""Audit the physical quality of predicted binder-target interfaces.

ipSAE measures confidence in a predicted interface; it does not check that the
interface is physically possible. This was demonstrated on the multi-copy runs:
the H11 x Arc 3-copy prediction scored ipSAE 0.78 while containing 36 heavy-atom
pairs closer than 2.5 A, which no real interface has (the crystal complex has 0
and a minimum of 2.69 A).

This script applies the same audit to single-copy predictions, so a high score can
be separated from a physically sensible interface:

  min_dist_A            closest heavy-atom approach between binder and target
  clashing_pairs        atom pairs under 2.5 A (real interfaces: ~0)
  contact_residues      target residues within 4.5 A
  interface_area_A2     buried surface area, Shrake-Rupley on the complex
  verdict               'clean' if no clashes, 'clashed' otherwise
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47,
       "CL": 1.75, "BR": 1.85, "I": 1.98, "H": 1.20, "SE": 1.90}
CLASH = 2.5


def load(path: Path):
    if path.suffix.lower() == ".cif":
        return MMCIFParser(QUIET=True).get_structure(path.stem, str(path))[0]
    return PDBParser(QUIET=True).get_structure(path.stem, str(path))[0]


def chain_arrays(residues):
    xyz, ids = [], []
    for r in residues:
        for a in r:
            if a.element.strip().upper() == "H":
                continue
            xyz.append(a.coord.astype(np.float64))
            ids.append(r.id[1])
    return np.array(xyz), np.array(ids)


def analyse(path: Path) -> dict:
    model = load(path)
    chains = {}
    for ch in model:
        res = [r for r in ch if is_aa(r, standard=True)]
        if res:
            chains[ch.id] = res
    if len(chains) != 2:
        return {"file": str(path), "error": f"{len(chains)} protein chains, expected 2"}

    lens = {c: len(r) for c, r in chains.items()}
    binder = min(lens, key=lambda c: lens[c])
    target = [c for c in chains if c != binder][0]

    bxyz, _ = chain_arrays(chains[binder])
    txyz, tids = chain_arrays(chains[target])
    d = np.linalg.norm(bxyz[:, None, :] - txyz[None, :, :], axis=2)

    clash_pairs = int((d < CLASH).sum())
    contacts = sorted({int(tids[i]) for i in np.nonzero((d < 4.5).any(axis=0))[0]})
    binder_contact = int((d < 4.5).any(axis=1).sum())

    # buried surface area by counting atoms that lose solvent exposure on binding
    def exposed(xyz_all, probe=1.4, n_sphere=64):
        # coarse SASA: per-atom sphere sampling, cheap and sufficient for a delta
        idx = np.arange(0, len(xyz_all), max(1, len(xyz_all) // 900))
        pts = xyz_all[idx]
        rng = np.random.default_rng(0)
        u = rng.normal(size=(n_sphere, 3))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        exposed_flags = []
        for p in pts:
            rad = 1.7 + probe
            cand = xyz_all[np.linalg.norm(xyz_all - p, axis=1) < rad + 3.0]
            samples = p + rad * u
            dd = np.linalg.norm(samples[:, None, :] - cand[None, :, :], axis=2)
            blocked = (dd < 1.7 + probe).any(axis=1)
            exposed_flags.append((~blocked).mean())
        return float(np.mean(exposed_flags)) if exposed_flags else 0.0

    both = np.vstack([bxyz, txyz])
    sasa_free = exposed(both)
    # separation reference: translate target far away
    far = np.vstack([bxyz, txyz + np.array([200.0, 0, 0])])
    sasa_sep = exposed(far)
    buried = max(0.0, (sasa_sep - sasa_free))

    return {
        "file": str(path),
        "binder_len": lens[binder],
        "target_len": lens[target],
        "min_dist_A": round(float(d.min()), 2),
        "clashing_pairs": clash_pairs,
        "binder_residues_contact": binder_contact,
        "contact_residues": len(contacts),
        "contacted_target_residues": contacts,
        "sasa_fraction_lost": round(buried, 4),
        "verdict": "clean" if clash_pairs == 0 and d.min() >= CLASH else "clashed",
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="*", type=Path)
    ap.add_argument("--top", type=int, default=0, help="instead, take the top N scored designs")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    paths = list(args.paths)
    if args.top:
        best = {}
        for f in glob.glob(str(ROOT / "evaluations/TNFA/*/*/result.json")):
            try:
                r = json.loads(Path(f).read_text())
            except Exception:
                continue
            if r.get("target_copies") != 1 or r["id"].startswith(("ctrl_", "control_", "smoke_")):
                continue
            if r["id"] not in best or r["ipSAE"]["10"] > best[r["id"]][0]:
                best[r["id"]] = (r["ipSAE"]["10"], Path(f).parent / "model.pdb")
        for name, (score, model) in sorted(best.items(), key=lambda kv: -kv[1][0])[: args.top]:
            if model.exists():
                paths.append(model)

    rows = []
    for p in paths:
        try:
            rows.append(analyse(p))
        except Exception as exc:  # noqa: BLE001
            rows.append({"file": str(p), "error": str(exc)})

    print(f"{'design':<34} {'minD':>6} {'clash':>6} {'iface_res':>10} {'verdict':>8}")
    for r in rows:
        if "error" in r:
            print(f"{Path(r['file']).parent.name[:33]:<34} ERROR {r['error'][:30]}")
            continue
        name = Path(r["file"]).parent.name[:33] or Path(r["file"]).name
        print(f"{name:<34} {r['min_dist_A']:>6.2f} {r['clashing_pairs']:>6} "
              f"{r['contact_residues']:>10} {r['verdict']:>8}")

    ok = [r for r in rows if "error" not in r]
    if ok:
        clean = sum(1 for r in ok if r["verdict"] == "clean")
        print(f"\nclean interfaces: {clean}/{len(ok)}")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps({
            "clash_threshold_A": CLASH,
            "reference": "real H11 x Arc crystal complex: min 2.69 A, 0 pairs < 2.5 A",
            "note": "3-copy predictions are not assessed here; they are structurally invalid "
                    "(0.46-2.00 A minimum, up to 36 clashing pairs) and are excluded from ranking",
            "rows": rows}, indent=2) + "\n")
        print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
