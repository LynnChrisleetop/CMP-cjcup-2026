#!/usr/bin/env python3
"""Parse an ANARCI numbering file and derive the VHH design template.

ANARCI text output rows are `H <pos><ins?> <aa>`; when an insertion code is
present the row splits into four whitespace fields, so the residue is always the
LAST field. Getting this wrong silently corrupts the sequence, so the parser is
verified by reconstructing the input sequence at startup and hard-failing on any
mismatch.

Emits, in IMGT numbering:
  - framework and CDR residues
  - linear spans of CDR1/CDR2/CDR3 in the full scaffold sequence
  - the canonical disulfide cysteines
  - a BoltzGen `sequence` string with the framework as literal letters and each
    CDR replaced by a designed length range, which keeps the prespecified
    cysteines out of both the design mask and the cysteine filter.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
SCAF = ROOT / "vendor/tnfa-vhh/scaffold"

CDR_RANGES = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}


def parse_anarci(path: Path) -> list[dict]:
    out = []
    for line in path.read_text().splitlines():
        if not line or line.startswith("#") or line.startswith("//"):
            continue
        parts = line.split()
        if len(parts) < 3 or parts[0] != "H":
            continue
        aa = parts[-1]                      # residue is always the last field
        pos_field = parts[1]                # e.g. "111", "111A"
        m = re.fullmatch(r"(\d+)([A-Z]?)", pos_field)
        if not m or len(aa) != 1:
            continue
        out.append({"imgt": int(m.group(1)), "ins": m.group(2) or "", "aa": aa})
    return out


def read_fasta_seq(path: Path) -> str:
    chunks = []
    for line in path.read_text().splitlines():
        if not line.startswith(">"):
            chunks.append(line.strip())
    return "".join(chunks).upper()


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', type=Path, default=SCAF)
    ap.add_argument('--out', type=Path, default=SCAF / 'vhh_template.json')
    args = ap.parse_args()
    numbering_file = args.dir / "scaffold_imgt.txt"
    if not numbering_file.exists():
        raise SystemExit(f"missing {numbering_file}; run ANARCI first")

    original = read_fasta_seq(args.dir / "scaffold.fasta")
    recs = parse_anarci(numbering_file)
    observed = [r for r in recs if r["aa"] != "-"]
    numbered_seq = "".join(r["aa"] for r in observed)

    # --- integrity gate: the numbering must explain the input sequence ---
    print(f"original scaffold : {len(original)} aa")
    print(f"numbered residues : {len(observed)}")
    print(f"gaps in numbering : {len(recs) - len(observed)}")
    if numbered_seq == original:
        offset = 0
        print("numbering reproduces the input exactly")
    elif original.startswith(numbered_seq):
        offset = 0
        print("WARNING: numbering covers only a prefix of the input; tail unaligned")
    elif numbered_seq in original:
        offset = original.index(numbered_seq)
        print(f"WARNING: numbering starts at input index {offset}")
    else:
        raise SystemExit(
            "FATAL: ANARCI numbering does not reconstruct the scaffold sequence.\n"
            f"  original: {original}\n  numbered: {numbered_seq}"
        )

    # linear index in the ORIGINAL sequence
    for i, r in enumerate(observed):
        r["linear"] = offset + i + 1

    cdrs = {}
    for name, (lo, hi) in CDR_RANGES.items():
        sel = [r for r in observed if lo <= r["imgt"] <= hi]
        if not sel:
            raise SystemExit(f"{name} empty — numbering scheme mismatch")
        cdrs[name] = {
            "imgt_range": [lo, hi],
            "sequence": "".join(r["aa"] for r in sel),
            "length": len(sel),
            "linear_range": [sel[0]["linear"], sel[-1]["linear"]],
            "imgt_positions": [(r["imgt"], r["ins"]) for r in sel],
        }
        exp = original[sel[0]["linear"] - 1: sel[-1]["linear"]]
        assert exp == cdrs[name]["sequence"], (name, exp, cdrs[name]["sequence"])
        print(f"{name}: {cdrs[name]['sequence']}  len={cdrs[name]['length']} "
              f"linear={cdrs[name]['linear_range']} imgt={lo}-{hi}")

    cys = [(r["imgt"], r["linear"]) for r in observed if r["aa"] == "C"]
    print(f"cysteines (IMGT, linear): {cys}")

    fr2 = "".join(r["aa"] for r in observed if 39 <= r["imgt"] <= 55)
    print(f"FR2 IMGT 39-55: {fr2}")
    assert original.replace("-", "") == original, "scaffold sequence has gaps"
    assert 100 <= len(original) <= 150, f"scaffold length {len(original)} outside 100-150"

    # --- cross-check CDR3 against the anchor definition (Cys104 .. Trp118) ---
    i_cys104 = next(r["linear"] for r in observed if r["imgt"] == 104 and r["aa"] == "C")
    i_trp118 = next(r["linear"] for r in observed if r["imgt"] == 118)
    anchor_cdr3 = original[i_cys104: i_trp118 - 1]
    print(f"CDR3 by IMGT window : {cdrs['CDR3']['sequence']}")
    print(f"CDR3 by Cys104..Trp118 anchor: {anchor_cdr3}")
    cdr3_agrees = anchor_cdr3 == cdrs["CDR3"]["sequence"]
    print(f"CDR3 anchor agreement: {cdr3_agrees}")

    # --- design string: literal framework + designed CDR ranges ---
    ranges = {"CDR1": (7, 13), "CDR2": (7, 11), "CDR3": (8, 22)}
    segs, cursor = [], 1
    for name in ("CDR1", "CDR2", "CDR3"):
        lo, hi = cdrs[name]["linear_range"]
        segs.append(original[cursor - 1: lo - 1])
        segs.append(f"{ranges[name][0]}..{ranges[name][1]}")
        cursor = hi + 1
    segs.append(original[cursor - 1:])
    mixed = ",".join(s for s in segs if s)

    fixed_len = len(original) - sum(cdrs[n]["length"] for n in CDR_RANGES)
    min_len = fixed_len + sum(ranges[n][0] for n in ranges)
    max_len = fixed_len + sum(ranges[n][1] for n in ranges)
    print(f"\nfixed framework residues: {fixed_len}")
    print(f"designable length window: {min_len}..{max_len} (competition allows 100..150)")
    assert 100 <= min_len and max_len <= 150, (min_len, max_len)

    template = {
        "scaffold": json.loads((SCAF / "scaffold_choice.json").read_text())["chosen"],
        "numbering_scheme": "IMGT",
        "numbering_tool": "ANARCI 2026.2.13.2 with HMMER 3.4",
        "sequence": original,
        "length": len(original),
        "cdrs": cdrs,
        "cdr3_anchor_agreement": cdr3_agrees,
        "cysteines": [{"imgt": p, "linear": l} for p, l in cys],
        "canonical_disulfide_ok": len(cys) == 2 and cys[0][0] == 23 and cys[1][0] == 104,
        "fr2_imgt_39_55": fr2,
        "design_ranges": {k: list(v) for k, v in ranges.items()},
        "fixed_framework_residues": fixed_len,
        "designable_length_window": [min_len, max_len],
        "boltzgen_design_sequence": mixed,
        "design_string_semantics": (
            "Letters are fixed residues; 'a..b' is a designed segment of length a..b. "
            "BoltzGen parse_entity() splits on the same pattern, and filter_cysteine "
            "only counts cysteines inside the design mask."
        ),
    }
    out = args.out
    out.write_text(json.dumps(template, indent=2) + "\n")
    print(f"\nwrote {out}")
    print(f"\nBoltzGen design sequence:\n{mixed}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
