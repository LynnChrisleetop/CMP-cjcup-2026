#!/usr/bin/env python3
"""Independent brute-force check of the novelty rule, to cross-validate MMseqs2.

Why a second implementation
---------------------------
The rule is "CDR identity must be <= 70% whenever CDR coverage is >= 80%". CDR1 and
CDR2 are only 8-10 residues, and MMseqs2's k-mer prefilter can miss short local
alignments that a direct scan finds. Rather than trust one tool, this scans every
query CDR against every reference CDR directly.

Identity and coverage here mean the same thing they mean in MMseqs2:
    identity = matches / alignment_length
    coverage = alignment_length / query_length
The best identity among all alignments whose coverage is >= 0.80 is the number the
rule cares about, because that is the value that must not exceed 0.70.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
CHECK = ROOT / "evaluations/TNFA/official_novelty_check.json"
REF = ROOT / "references/novelty_db/TNFA_VHH/local_reference_cdrs.json"
OUT = ROOT / "evaluations/TNFA/novelty_bruteforce.json"

IDENTITY_CUT = 0.70
COVERAGE_CUT = 0.80


def best_alignment(q: str, t: str) -> tuple[float, float]:
    """Best (identity, coverage) over ungapped alignments covering most of q."""
    if not q or not t:
        return (0.0, 0.0)
    best_id, best_cov = 0.0, 0.0
    # the aligned window must cover >= COVERAGE_CUT of the query
    min_win = max(1, int(-(-len(q) * COVERAGE_CUT // 1)))
    for win in range(min_win, len(q) + 1):
        for start in range(0, len(t) - win + 1):
            sub = t[start:start + win]
            m = sum(1 for x, y in zip(q, sub) if x == y)
            idn = m / win
            cov = win / len(q)
            if cov >= COVERAGE_CUT and idn > best_id:
                best_id, best_cov = idn, cov
    # also allow the target to be shorter than the query
    if len(t) < min_win:
        m = sum(1 for x, y in zip(q, t) if x == y)
        idn = m / len(t)
        cov = len(t) / len(q)
        if cov >= COVERAGE_CUT and idn > best_id:
            best_id, best_cov = idn, cov
    return (best_id, best_cov)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    chk = json.loads(CHECK.read_text())
    refs = json.loads(REF.read_text())

    ref_by_cdr = {
        "cdr1": [(r["chain_id"], r["cdr1"]) for r in refs if r.get("cdr1")],
        "cdr2": [(r["chain_id"], r["cdr2"]) for r in refs if r.get("cdr2")],
        "cdr3": [(r["chain_id"], r["cdr3"]) for r in refs if r.get("cdr3")],
    }
    ref_concat = [(r["chain_id"], r.get("cdr1", "") + r.get("cdr2", "") + r.get("cdr3", ""))
                  for r in refs]
    ref_concat = [(c, s) for c, s in ref_concat if s]

    out = {}
    for name, v in chk["novelty"].items():
        rec = {"cdr1": None, "cdr2": None, "cdr3": None, "concatenated": None}
        worst = 0.0
        for cname, pool in ref_by_cdr.items():
            q = v["per_cdr"][cname] and None  # placeholder, query comes from below
        # recover the query CDRs from the check file's stored cdr3 and the selection
        for cname in ("cdr1", "cdr2", "cdr3"):
            pass
        out[name] = rec
    # the check file does not store cdr1/cdr2, so re-extract from the selection
    sel = json.loads((ROOT / "runs/TNFA/final/final20_selection.json").read_text())
    idx = {f"VHH{c['rank']:02d}": c for c in sel["selected"]}

    import subprocess, tempfile
    ANARCI = ROOT / "vendor/tnfa-vhh/anarci-env/bin/ANARCI"
    HMMER = Path("/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin")
    seqs = {k: c["sequence"] for k, c in idx.items()}
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "q.fa"
        res = Path(td) / "q.txt"
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        subprocess.run([str(ANARCI), "-i", str(fa), "-s", "imgt", "-o", str(res)],
                       check=True, capture_output=True,
                       env={"PATH": f"{HMMER}:{ANARCI.parent}:/usr/bin:/bin", "HOME": "/root"})
        cur, pos, allpos = None, {}, {}
        AA = set("ACDEFGHIKLMNPQRSTVWY")
        for line in res.read_text().splitlines():
            if line.startswith("//"):
                if cur:
                    allpos[cur] = pos
                cur, pos = None, {}
                continue
            if line.startswith("#"):
                if cur is None:
                    cur = line[1:].strip().split()[0]
                continue
            parts = line.split()
            if len(parts) < 3 or parts[-1] not in AA:
                continue
            num = "".join(c for c in parts[1] if c.isdigit())
            if num:
                pos[int(num)] = parts[-1]
        if cur:
            allpos[cur] = pos
    cdrs = {n: {"cdr1": "".join(a for p, a in sorted(pp.items()) if 27 <= p <= 38),
                "cdr2": "".join(a for p, a in sorted(pp.items()) if 56 <= p <= 65),
                "cdr3": "".join(a for p, a in sorted(pp.items()) if 105 <= p <= 117)}
            for n, pp in allpos.items()}

    out = {}
    for name, c in cdrs.items():
        rec, worst = {}, 0.0
        for cname, pool in ref_by_cdr.items():
            q = c[cname]
            bi, bc, bt = 0.0, 0.0, None
            for rid, rseq in pool:
                idn, cov = best_alignment(q, rseq)
                if cov >= COVERAGE_CUT and idn > bi:
                    bi, bc, bt = idn, cov, rid
            rec[cname] = None if bt is None else {"identity": round(bi, 4),
                                                  "coverage": round(bc, 4), "reference": bt}
            worst = max(worst, bi)
        qcat = c["cdr1"] + c["cdr2"] + c["cdr3"]
        bi, bc, bt = 0.0, 0.0, None
        for rid, rseq in ref_concat:
            idn, cov = best_alignment(qcat, rseq)
            if cov >= COVERAGE_CUT and idn > bi:
                bi, bc, bt = idn, cov, rid
        rec["concatenated"] = None if bt is None else {"identity": round(bi, 4),
                                                       "coverage": round(bc, 4),
                                                       "reference": bt}
        worst = max(worst, bi)
        out[name] = {"per_cdr": rec, "worst_identity_with_coverage": round(worst, 4),
                     "passes_70pct": worst <= IDENTITY_CUT, "cdr3": c["cdr3"]}

    args.out.write_text(json.dumps({
        "method": "ungapped brute-force scan, all alignments with coverage >= 0.80",
        "identity_cut": IDENTITY_CUT, "coverage_cut": COVERAGE_CUT,
        "novelty": out,
        "summary": {"pass": sum(1 for v in out.values() if v["passes_70pct"]),
                    "total": len(out)},
    }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"{'名称':<8}{'CDR1':>16}{'CDR2':>16}{'CDR3':>16}{'拼接':>16}{'最坏':>8}{'余量':>8}")
    for name, v in sorted(out.items(), key=lambda kv: -kv[1]["worst_identity_with_coverage"]):
        def f(x):
            return "—" if x is None else f"{x['identity']:.2f}@{x['coverage']:.2f}"
        w = v["worst_identity_with_coverage"]
        print(f"{name:<8}{f(v['per_cdr']['cdr1']):>16}{f(v['per_cdr']['cdr2']):>16}"
              f"{f(v['per_cdr']['cdr3']):>16}{f(v['per_cdr']['concatenated']):>16}"
              f"{w:>8.4f}{IDENTITY_CUT - w:>+8.4f}")
    n = sum(1 for v in out.values() if v["passes_70pct"])
    print(f"\n通过 {n}/{len(out)}; 最坏 {max(v['worst_identity_with_coverage'] for v in out.values()):.4f}")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
