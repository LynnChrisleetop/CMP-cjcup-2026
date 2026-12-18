#!/usr/bin/env python3
"""Report novelty status for the top-scoring candidates under both readings.

The competition says identity must be <= 70% when CDR coverage is >= 80%. It does
not say whether "CDR coverage" means each CDR separately or the CDR region as a
whole. The two readings differ a lot in strictness: an 8-residue CDR1 hits 100%
identity against a large reference set far more easily than a 35-residue combined
CDR region does.

This script reports both, and labels which candidates are safe under the strict
reading so selection can prefer them.
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def identity(a: str, b: str) -> tuple[float, float]:
    if not a or not b:
        return 0.0, 0.0
    n = min(len(a), len(b))
    idn = sum(1 for x, y in zip(a, b) if x == y) / n
    cov = n / max(len(a), len(b))
    return idn, cov


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", type=Path, default=ROOT / "references/novelty_db/TNFA_VHH/local_reference_cdrs.json")
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--top", type=int, default=30)
    ap.add_argument("--out", type=Path, default=ROOT / "evaluations/TNFA/novelty_top.json")
    args = ap.parse_args()

    refs = json.loads(args.refs.read_text())
    tmpl = json.loads(args.template.read_text())
    cdr_t = tmpl["cdrs"]

    # collect best score per design
    best = {}
    for f in glob.glob(str(ROOT / "evaluations/TNFA/*/*/result.json")):
        try:
            r = json.loads(Path(f).read_text())
        except Exception:
            continue
        if r["id"].startswith("control_"):
            continue
        key = r["id"]
        if key not in best or r["ipSAE"]["10"] > best[key]:
            best[key] = r["ipSAE"]["10"]

    # sequences
    seqs = {}
    for pat in ("runs/TNFA/**/binders*.json", "runs/TNFA/**/*_invfold.json",
                "runs/TNFA/**/face_all_invfold.json"):
        for p in glob.glob(str(ROOT / pat), recursive=True):
            try:
                d = json.loads(Path(p).read_text())
            except Exception:
                continue
            if isinstance(d, dict):
                for k, v in d.items():
                    if isinstance(v, str) and 100 <= len(v) <= 150:
                        seqs.setdefault(k, v)

    rows = []
    for name, score in sorted(best.items(), key=lambda kv: -kv[1])[: args.top]:
        seq = seqs.get(name)
        if seq is None:
            rows.append({"id": name, "score": score, "status": "sequence_not_found"})
            continue
        c = {lab: seq[cdr_t[lab]["linear_range"][0] - 1: cdr_t[lab]["linear_range"][1]]
             for lab in ("CDR1", "CDR2", "CDR3")}
        combined = c["CDR1"] + c["CDR2"] + c["CDR3"]

        per = {"CDR1": (0.0, 0.0, None), "CDR2": (0.0, 0.0, None), "CDR3": (0.0, 0.0, None)}
        comb = (0.0, 0.0, None)
        for r in refs:
            for lab in ("CDR1", "CDR2", "CDR3"):
                idn, cov = identity(c[lab], r[lab.lower()])
                if cov >= 0.80 and idn > per[lab][0]:
                    per[lab] = (idn, cov, r["chain_id"])
            rc = (r["cdr1"] or "") + (r["cdr2"] or "") + (r["cdr3"] or "")
            idn, cov = identity(combined, rc)
            if cov >= 0.80 and idn > comb[0]:
                comb = (idn, cov, r["chain_id"])

        worst_single = max(per.values(), key=lambda t: t[0])
        strict_fail = worst_single[0] > 0.70
        combined_fail = comb[0] > 0.70
        rows.append({
            "id": name,
            "score_ipSAE10": round(score, 4),
            "cdrs": c,
            "per_cdr": {k: {"identity": round(v[0], 3), "coverage": round(v[1], 3), "match": v[2]}
                        for k, v in per.items()},
            "combined_cdr": {"identity": round(comb[0], 3), "coverage": round(comb[1], 3), "match": comb[2]},
            "fails_strict_per_cdr_reading": strict_fail,
            "fails_combined_cdr_reading": combined_fail,
            "verdict": ("reject_strict" if strict_fail else
                        "reject_combined" if combined_fail else "clear_locally"),
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "reference_size": len(refs),
        "rule_interpretation": "both per-CDR and combined-CDR readings computed; "
                               "the strict reading is used for selection",
        "rows": rows,
    }, indent=2) + "\n")

    print(f"{'design':<32} {'score':>7} {'strictly':>9} {'combined':>9}  worst single CDR")
    for r in rows:
        if "score_ipSAE10" not in r:
            print(f"{r['id']:<32}  {r['status']}")
            continue
        ws = max(r["per_cdr"].items(), key=lambda kv: kv[1]["identity"])
        print(f"{r['id']:<32} {r['score_ipSAE10']:>7.4f} "
              f"{'FAIL' if r['fails_strict_per_cdr_reading'] else 'clear':>9} "
              f"{'FAIL' if r['fails_combined_cdr_reading'] else 'clear':>9}  "
              f"{ws[0]} id={ws[1]['identity']:.2f} cov={ws[1]['coverage']:.2f} vs {ws[1]['match']}")

    n_clear = sum(1 for r in rows if r.get("verdict") == "clear_locally")
    print(f"\nlocally clear: {n_clear}/{len(rows)}  (strict per-CDR reading)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
