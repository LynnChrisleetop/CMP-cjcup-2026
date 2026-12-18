#!/usr/bin/env python3
"""Compliance screening for competition VHH candidates (TNF-alpha track).

The existing project tool `tools/check_sequence_compliance.py` hard-codes a
40-100 aa window for minibinders and has no length switch, so it cannot be used
for VHH. This is the VHH counterpart.

Two-layer design:

1. STRUCTURAL check (primary). Every candidate is built from the fixed VHH
   framework plus designed CDRs, so the sequence must decompose exactly as
   FR1 + CDR1 + FR2 + CDR2 + FR3 + CDR3 + FR4 with every framework segment
   byte-identical to the template. When it does, the canonical cysteines and the
   FR2 hallmarks are correct by construction and the CDR boundaries are known
   without renumbering.

2. RULE check. Enforces the published competition constraints and the
   developability gates agreed in the preregistration.

Nothing here certifies official compliance. Novelty against the organiser's
frozen reference library cannot be established locally.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
# motifs that must not appear in a submitted mature single domain
FORBIDDEN_MOTIFS = {
    "hexahistidine": "HHHHHH",
    "flag_tag": "DYKDDDDK",
    "myc_tag": "EQKLISEEDL",
    "ha_tag": "YPYDVPDYA",
    "strep_tag_ii": "WSHPQFEK",
    "v5_tag": "GKPIPNPLLGLDST",
    "twin_strep": "WSHPQFEKGGGSGGGSGGSAWSHPQFEK",
}
# signal-peptide-like hydrophobic N-terminal leader
SIGNAL_LIKE = re.compile(r"^M[^A-Z]*[A-Z]{8,}")

HYDROPHOBIC = set("AVILMFWCY")


def read_fasta(path: Path) -> dict[str, str]:
    out, name, chunks = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                out[name] = "".join(chunks).upper()
            name = line[1:].strip().split()[0] if line[1:].strip() else "unnamed"
            chunks = []
        elif line.strip():
            if name is None:
                raise SystemExit(f"{path}: sequence before first header")
            chunks.append(line.strip())
    if name is not None:
        out[name] = "".join(chunks).upper()
    if not out:
        raise SystemExit(f"{path}: empty")
    return out


def net_charge(seq: str) -> float:
    return (seq.count("K") + seq.count("R") + seq.count("H") * 0.1) - (
        seq.count("D") + seq.count("E"))


def gravy(seq: str) -> float:
    kd = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2,
              I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9,
              Y=-1.3, V=4.2)
    return sum(kd[a] for a in seq) / len(seq)


def max_hydrophobic_run(seq: str) -> int:
    best = cur = 0
    for a in seq:
        if a in HYDROPHOBIC:
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return best


def decompose(seq: str, fr: list[str]) -> dict | None:
    """Match seq against FR1 c1 FR2 c2 FR3 c3 FR4; return the CDR segments."""
    fr1, fr2, fr3, fr4 = fr
    if not seq.startswith(fr1):
        return None
    i = len(fr1)
    j = seq.find(fr2, i)
    if j < 0:
        return None
    cdr1 = seq[i:j]
    i = j + len(fr2)
    j = seq.find(fr3, i)
    if j < 0:
        return None
    cdr2 = seq[i:j]
    i = j + len(fr3)
    j = seq.find(fr4, i)
    if j < 0:
        return None
    cdr3 = seq[i:j]
    tail = seq[j + len(fr4):]
    if tail:  # anything after FR4 is not part of the domain
        return None
    return {"CDR1": cdr1, "CDR2": cdr2, "CDR3": cdr3}


def check_one(name: str, seq: str, tmpl: dict) -> dict:
    cdrs_t = tmpl["cdrs"]
    errs, warns = [], []

    # --- rule layer ---
    if not 100 <= len(seq) <= 150:
        errs.append(f"length_{len(seq)}_outside_100_150")
    bad = set(seq) - AA20
    if bad:
        errs.append(f"nonstandard_residues:{''.join(sorted(bad))}")
    if any(m in seq for m in FORBIDDEN_MOTIFS.values()):
        errs.append("tag_or_fusion_motif_present")
    if SIGNAL_LIKE.match(seq):
        errs.append("signal_peptide_like_leader")
    if re.search(r"N[^P][ST]", seq):
        errs.append("n_glycosylation_sequon")
    if "N" in seq[1:] and seq.startswith("N"):
        warns.append("n_terminal_asparagine")

    n_cys = seq.count("C")
    if n_cys not in (2, 4):
        errs.append(f"cys_count_{n_cys}_expected_2_or_4")
    elif n_cys == 4:
        warns.append("extra_cysteine_pair_requires_disclosure")

    # --- structural layer ---
    fr = [tmpl["sequence"][: tmpl["cdrs"]["CDR1"]["linear_range"][0] - 1],
          tmpl["sequence"][tmpl["cdrs"]["CDR1"]["linear_range"][1]:
                           tmpl["cdrs"]["CDR2"]["linear_range"][0] - 1],
          tmpl["sequence"][tmpl["cdrs"]["CDR2"]["linear_range"][1]:
                           tmpl["cdrs"]["CDR3"]["linear_range"][0] - 1],
          tmpl["sequence"][tmpl["cdrs"]["CDR3"]["linear_range"][1]:]]
    parts = decompose(seq, fr)
    if parts is None:
        errs.append("framework_not_preserved")
    else:
        lo = tmpl["design_ranges"]
        for c in ("CDR1", "CDR2", "CDR3"):
            a, b = lo[c]
            if not a <= len(parts[c]) <= b:
                errs.append(f"{c}_length_{len(parts[c])}_outside_{a}_{b}")

    # --- developability gates (preregistered) ---
    # Guard on the alphabet first: a malformed sequence (chain-break markers, an
    # unexpected character from a malformed structure) must be reported as a
    # violation, not crash the whole batch.
    standard = set(seq) <= AA20
    if standard:
        chg = net_charge(seq)
        if abs(chg) > 6:
            errs.append(f"net_charge_{chg:+.1f}_exceeds_6")
        g = gravy(seq)
        if g > 0.1:
            warns.append(f"gravy_{g:+.2f}_high")
        run = max_hydrophobic_run(seq)
        if run > 7:
            errs.append(f"hydrophobic_run_{run}_exceeds_7")
        elif run > 5:
            warns.append(f"hydrophobic_run_{run}")
    else:
        chg, g, run = float("nan"), float("nan"), -1

    digest = hashlib.sha256(seq.encode()).hexdigest()
    return {
        "id": name,
        "length": len(seq),
        "sequence_sha256": digest,
        "framework_preserved": parts is not None,
        "cdrs": parts if parts is not None else None,
        "n_cys": n_cys,
        "canonical_disulfide_intact": parts is not None and n_cys == 2,
        "net_charge": round(chg, 2),
        "gravy": round(g, 3),
        "max_hydrophobic_run": run,
        "errors": errs,
        "warnings": warns,
        "passes_internal_precheck": not errs,
        "not_checked_here": [
            "official_novelty_vs_frozen_reference_library",
            "experimental_binding",
            "antigen_specificity",
        ],
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta", type=Path)
    ap.add_argument("--template", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    tmpl = json.loads(args.template.read_text())
    records = read_fasta(args.fasta)
    results = [check_one(n, s, tmpl) for n, s in records.items()]

    seen: dict[str, str] = {}
    for r in results:
        if r["sequence_sha256"] in seen:
            r["errors"].append(f"duplicate_sequence:{seen[r['sequence_sha256']]}")
            r["passes_internal_precheck"] = False
        else:
            seen[r["sequence_sha256"]] = r["id"]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(results, indent=2) + "\n")
    n_pass = sum(r["passes_internal_precheck"] for r in results)
    print(f"records: {len(results)}  pass: {n_pass}  fail: {len(results) - n_pass}")
    for r in results:
        if not r["passes_internal_precheck"]:
            print(f"  FAIL {r['id']} len={r['length']}: {', '.join(r['errors'])}")
    return 0 if n_pass == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
