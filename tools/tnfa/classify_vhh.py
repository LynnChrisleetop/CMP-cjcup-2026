#!/usr/bin/env python3
"""Classify reference chains as VHH (single-domain) vs VH (needs a VL partner).

Why this matters
----------------
Real anti-TNF chains scored 0.0000 under the official monomer protocol, while our
designed binders scored up to 0.52. Before concluding anything about the scorer,
we must rule out a trivial explanation: a VH domain taken from a Fab does not bind
its antigen alone — it needs its VL partner — so scoring it as a single chain is a
mismatched control.

The VHH/VH distinction is read off the IMGT FR2 hallmark positions
(42, 44, 45, 47): camelid VHHs carry hydrophilic residues there (typically
Y/F at 42, E at 44, R at 45, L at 47) because that face is solvent-exposed
instead of pairing with VL, whereas VH keeps the hydrophobic VL interface.

Also reports which PDB entry each chain came from so the ligand context can be
checked if needed.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
ANARCI = ROOT / "vendor/tnfa-vhh/anarci-env/bin/ANARCI"
HMMER = Path("/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin")

FR2_HALLMARK = (42, 44, 45, 47)
HYDROPHOBIC = set("AVILMFWCY")


def anarci_number(seqs: dict[str, str]) -> dict[str, dict[int, str]]:
    if not seqs:
        return {}
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "in.fasta"
        out = Path(td) / "out.txt"
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        env = {"PATH": f"{HMMER}:{ANARCI.parent}:/usr/bin:/bin", "HOME": "/root"}
        rc = subprocess.run([str(ANARCI), "-i", str(fa), "-s", "imgt", "-o", str(out)],
                            capture_output=True, text=True, env=env)
        if rc.returncode != 0 or not out.exists():
            print("ANARCI failed:", rc.stderr[-300:], file=sys.stderr)
            return {}
        text = out.read_text()

    known = set(seqs)
    result: dict[str, dict[int, str]] = {}
    current, numbering = None, {}
    def finalize():
        if current and numbering:
            result[current] = dict(numbering)
    for line in text.splitlines():
        if line.startswith("#"):
            cand = line[1:].strip()
            if cand in known:
                finalize()
                current, numbering = cand, {}
            continue
        if line.startswith("//") or not line:
            continue
        parts = line.split()
        if len(parts) >= 3:
            m = re.fullmatch(r"(\d+)([A-Z]?)", parts[1])
            if m:
                numbering[int(m.group(1))] = parts[-1]
    finalize()
    return result


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", type=Path, default=ROOT / "references/novelty_db/TNFA_VHH/local_reference_cdrs.json")
    ap.add_argument("--controls", type=Path, default=ROOT / "runs/TNFA/controls/tnf_control_binders.json")
    ap.add_argument("--out", type=Path, default=ROOT / "runs/TNFA/controls/vhh_classification.json")
    args = ap.parse_args()

    refs = json.loads(args.refs.read_text())
    single = {r["chain_id"]: r["full"] for r in refs if 100 <= len(r["full"]) <= 150}
    num = anarci_number(single)
    print(f"numbered {len(num)}/{len(single)} single-domain chains")

    rows = []
    for cid, positions in num.items():
        hall = {str(p): positions.get(p, "-") for p in FR2_HALLMARK}
        letters = [positions.get(p) for p in FR2_HALLMARK]
        letters = [a for a in letters if a and a != "-"]
        n_hydrophobic = sum(1 for a in letters if a in HYDROPHOBIC)
        # VHH signature: at most one hydrophobic among the four hallmark positions
        cls = "VHH_like" if n_hydrophobic <= 1 else "VH_like_needs_VL"
        rows.append({
            "chain_id": cid,
            "entry": cid.split("_")[0],
            "length": len(single[cid]),
            "fr2_hallmarks": hall,
            "n_hydrophobic_hallmarks": n_hydrophobic,
            "classification": cls,
        })

    counts = Counter(r["classification"] for r in rows)
    print(f"classification: {dict(counts)}")

    vhh = [r for r in rows if r["classification"] == "VHH_like"]
    print(f"\nVHH-like chains (genuine single-domain binders): {len(vhh)}")
    for r in sorted(vhh, key=lambda x: x["chain_id"])[:15]:
        print(f"  {r['chain_id']:<16} len={r['length']:>4} hallmarks={r['fr2_hallmarks']}")

    # classify the controls that were actually scored
    if args.controls.exists():
        ctrl = json.loads(args.controls.read_text())
        ctrl_ids = [c["id"].replace("ctrl_", "") for c in ctrl["controls"]]
        print("\nclassification of the scored controls:")
        for cid in ctrl_ids:
            hit = next((r for r in rows if r["chain_id"] == cid), None)
            if hit:
                print(f"  {cid:<16} {hit['classification']:<18} hallmarks={hit['fr2_hallmarks']}")
            else:
                print(f"  {cid:<16} not classified")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "method": "IMGT FR2 hallmarks 42/44/45/47; <=1 hydrophobic => VHH-like",
        "counts": dict(counts),
        "vhh_like": [r["chain_id"] for r in vhh],
        "rows": rows,
    }, indent=2) + "\n")
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
