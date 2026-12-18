#!/usr/bin/env python3
"""Derive rim-epitope variants from the SASA analysis.

The first reachable-interface-rim epitope (`rim-1`) produced the only designs so
far that ESMFold2 recognises as an interface (ipSAE_d10 0.35, ipTM 0.68), while
flat exposed faces and the buried inter-subunit groove did not. Rim sites are the
exposed edge of a subunit cleft, which gives a binder a concave surface it can
wrap, so this script generates neighbouring variants of that site instead of
spending more compute on the shapes that already failed.

Variants are produced by taking the rim residues plus nearby partly-exposed
residues and emitting several overlapping subsets, so the batches explore
slightly different paratope footprints without leaving the successful region.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sasa", type=Path, default=ROOT / "runs/TNFA/epitopes-20261128/epitopes_sasa.json")
    ap.add_argument("--remap", type=Path, default=ROOT / "runs/TNFA/rfdiffusion-20261128/contig.json")
    ap.add_argument("--out-dir", type=Path, default=ROOT / "runs/TNFA/design-20261128/specs_rim")
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--target-pdb", type=Path, default=ROOT / "targets/TNFA/prepared/2026-11-28/TNFA_trimer.pdb")
    args = ap.parse_args()

    sasa = json.loads(args.sasa.read_text())
    per = {r["resnum"]: r for r in sasa["per_residue"]}
    # Use the *grouped* rim epitope that actually worked, not the full scattered
    # rim_residues list (which contains 24 residues spread over the whole subunit
    # and is not a contiguous site).
    rim_group = next((e for e in sasa["epitopes"] if e["style"] == "reachable_interface_rim"), None)
    if rim_group is None:
        raise SystemExit("no reachable_interface_rim epitope in the SASA output")
    rim = rim_group["residues"]

    # grow the rim by including residues adjacent to it that still have some exposure
    grown = set(rim)
    for r in rim:
        for d in (-1, 1, 2, -2):
            cand = r + d
            if cand in per and per[cand]["rsa"] >= 0.08:
                grown.add(cand)
    grown = sorted(grown)
    print(f"rim group (worked): {rim}  mean_rsa={rim_group.get('mean_rsa')}")
    print(f"grown set         : {grown}")

    def patch(center: int, half: int) -> list[int]:
        return [r for r in grown if abs(r - center) <= half]

    variants = {
        "rim-1a": sorted(set(rim)),                       # exact original site
        "rim-1b": sorted(set(rim) | set(patch(min(rim), 4))),
        "rim-1c": sorted(set(rim) | set(patch(max(rim), 4))),
        "rim-1d": sorted(set(patch(int(sum(rim) / len(rim)), 5))),  # centred, wider
    }

    tmpl = json.loads(args.template.read_text())
    design_seq = tmpl["boltzgen_design_sequence"]
    args.out_dir.mkdir(parents=True, exist_ok=True)

    manifest = []
    for name, res in variants.items():
        if len(res) < 4:
            print(f"  skip {name}: only {len(res)} residues")
            continue
        spec = {
            "entities": [
                {"protein": {"id": "D", "sequence": design_seq}},
                {
                    "file": {
                        "path": str(args.target_pdb),
                        "include": [{"chain": {"id": c}} for c in ("A", "B", "C")],
                        "binding_types": [
                            {"chain": {"id": "A", "binding": ",".join(str(r) for r in res)}}
                        ],
                        "structure_groups": "all",
                    }
                },
            ]
        }
        dest = args.out_dir / f"{name}.yaml"
        dest.write_text(json.dumps(spec, indent=2) + "\n")
        manifest.append({"name": name, "residues": res, "n": len(res), "spec": str(dest)})
        print(f"  wrote {dest.name:<12} n={len(res):<3} {res}")

    (args.out_dir / "manifest.json").write_text(json.dumps({
        "derived_from": "epitopes_sasa.json rim_residues",
        "rim_original": rim,
        "grown": grown,
        "variants": manifest,
        "note": "numbering is the 1TNF PDB numbering used by the target PDB",
    }, indent=2) + "\n")
    print(f"\n{len(manifest)} rim variants -> {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
