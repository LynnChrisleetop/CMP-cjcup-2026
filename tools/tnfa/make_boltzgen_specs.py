#!/usr/bin/env python3
"""Generate BoltzGen design specs for the TNF-alpha VHH track.

Each spec pairs the fixed VHH framework (literal letters) with designed CDR
length ranges, and points at the curated 1TNF trimer with one epitope's residues
declared as the binding site.

Why the sequence is written this way
------------------------------------
BoltzGen's `parse_entity()` tokenises a protein `sequence` with
`\\d+\\.\\.\\d+|\\d+|[a-zA-Z]`, so literal letters become fixed residues and a
`a..b` token becomes a designed segment of that length. Putting the framework in
as letters means:

  * the two canonical cysteines (IMGT 23 and 104) are *prespecified* residues —
    `filter.py` documents that `filter_cysteine` only counts cysteines inside the
    design mask ("prespecified cysteins in the design are not counted"), so the
    filter stays on and the disulfide survives;
  * `--inverse_fold_avoid C` (the nanobody default) only suppresses *new* CDR
    cysteines, which is what we want: exactly two cysteines, both framework.

The obvious alternative — passing a bare "120..130" and hoping for a VHH fold —
would trip exactly the trap this avoids.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--epitopes", type=Path, default=ROOT / "runs/TNFA/epitopes-20261128/epitopes.json")
    ap.add_argument("--target-pdb", type=Path, default=ROOT / "targets/TNFA/prepared/2026-11-28/TNFA_trimer.pdb")
    ap.add_argument("--out-dir", type=Path, default=ROOT / "runs/TNFA/design-20261128/specs")
    ap.add_argument("--only", nargs="*", default=None, help="restrict to these epitope names")
    args = ap.parse_args()

    tmpl = json.loads(args.template.read_text())
    epi = json.loads(args.epitopes.read_text())
    design_seq = tmpl["boltzgen_design_sequence"]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for e in epi["epitopes"]:
        if args.only and e["name"] not in args.only:
            continue
        spec = {
            "entities": [
                {"protein": {"id": "D", "sequence": design_seq}},
                {
                    "file": {
                        "path": str(args.target_pdb),
                        "include": [{"chain": {"id": c}} for c in ("A", "B", "C")],
                        "binding_types": [
                            {"chain": {"id": e["chain"], "binding": ",".join(str(r) for r in e["residues"])}}
                        ],
                        "structure_groups": "all",
                    }
                },
            ]
        }
        # BoltzGen rejects spec filenames matching _\d+\.yaml (reserved for its own
        # internal file indexing), so underscores before the index are turned into
        # hyphens: "groove_1" -> "groove-1.yaml".
        dest = args.out_dir / f"{e['name'].replace('_', '-')}.yaml"
        dest.write_text(json.dumps(spec, indent=2) + "\n")
        written.append((e["name"], dest, len(e["residues"])))
        print(f"wrote {dest.name:<16} epitope={e['name']:<12} n_res={len(e['residues']):<3} style={e['style']}")

    manifest = {
        "template": str(args.template),
        "scaffold_entry": tmpl["scaffold"]["entry"],
        "design_sequence": design_seq,
        "designable_length_window": tmpl["designable_length_window"],
        "canonical_disulfide_ok": tmpl["canonical_disulfide_ok"],
        "target_pdb": str(args.target_pdb),
        "target_chains": ["A", "B", "C"],
        "design_chain": "D",
        "specs": [{"epitope": n, "path": str(p), "n_target_residues": k} for n, p, k in written],
        "cysteine_safeguard": (
            "framework cysteines are literal letters in the sequence field, therefore "
            "prespecified and outside the design mask; filter_cysteine stays true and "
            "inverse_fold_avoid stays 'C' so no spurious CDR cysteine is introduced"
        ),
    }
    (args.out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\n{len(written)} specs -> {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
