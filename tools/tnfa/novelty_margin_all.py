#!/usr/bin/env python3
"""Compute the novelty margin for every eligible candidate, not just the final 20.

The organiser's reply fixed the novelty rule as "CDR identity <= 70% when CDR coverage
>= 80%", and confirmed there is no real-time check: a violation is only discovered after
the deadline, which means the slot is wasted. Margin therefore matters as much as the
pass itself, and our reference library is smaller than the organiser's, so a candidate
sitting at 0.67 against 356 chains is not safe.

This scans every candidate that already passed the other gates.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
REF = ROOT / "references/novelty_db/TNFA_VHH/local_reference_cdrs.json"
SEL = ROOT / "runs/TNFA/final/all_gated.json"
OUT = ROOT / "evaluations/TNFA/novelty_margin_all.json"
ANARCI = ROOT / "vendor/tnfa-vhh/anarci-env/bin/ANARCI"
HMMER = Path("/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin")

COVERAGE_CUT = 0.80


def best_alignment(q: str, t: str) -> tuple[float, float]:
    if not q or not t:
        return (0.0, 0.0)
    best_id, best_cov = 0.0, 0.0
    min_win = max(1, int(-(-len(q) * COVERAGE_CUT // 1)))
    for win in range(min_win, len(q) + 1):
        for start in range(0, len(t) - win + 1):
            sub = t[start:start + win]
            idn = sum(1 for x, y in zip(q, sub) if x == y) / win
            if idn > best_id:
                best_id, best_cov = idn, win / len(q)
    if len(t) < min_win:
        idn = sum(1 for x, y in zip(q, t) if x == y) / len(t)
        cov = len(t) / len(q)
        if cov >= COVERAGE_CUT and idn > best_id:
            best_id, best_cov = idn, cov
    return (best_id, best_cov)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--min-score", type=float, default=0.05)
    args = ap.parse_args()

    src = json.loads(SEL.read_text())
    cands = src.get("candidates") or src["selected"]
    refs = json.loads(REF.read_text())
    pools = {k: [(r["chain_id"], r[k]) for r in refs if r.get(k)] for k in ("cdr1", "cdr2", "cdr3")}
    concat = [(r["chain_id"], r.get("cdr1", "") + r.get("cdr2", "") + r.get("cdr3", ""))
              for r in refs]
    concat = [(c, s) for c, s in concat if s]

    seqs = {f"C{i:02d}": c["sequence"] for i, c in enumerate(cands, 1)}
    with tempfile.TemporaryDirectory() as td:
        fa, res = Path(td) / "q.fa", Path(td) / "q.txt"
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

    def cdrs_of(pp):
        return {"cdr1": "".join(a for p, a in sorted(pp.items()) if 27 <= p <= 38),
                "cdr2": "".join(a for p, a in sorted(pp.items()) if 56 <= p <= 65),
                "cdr3": "".join(a for p, a in sorted(pp.items()) if 105 <= p <= 117)}

    out = {}
    for i, c in enumerate(cands, 1):
        key = f"C{i:02d}"
        if key not in allpos:
            continue
        cd = cdrs_of(allpos[key])
        worst, where = 0.0, None
        for cname, pool in pools.items():
            q = cd[cname]
            bi, bt = 0.0, None
            for rid, rseq in pool:
                idn, cov = best_alignment(q, rseq)
                if cov >= COVERAGE_CUT and idn > bi:
                    bi, bt = idn, rid
            if bi > worst:
                worst, where = bi, f"{cname}:{bt}"
        qcat = cd["cdr1"] + cd["cdr2"] + cd["cdr3"]
        bi, bt = 0.0, None
        for rid, rseq in concat:
            idn, cov = best_alignment(qcat, rseq)
            if cov >= COVERAGE_CUT and idn > bi:
                bi, bt = idn, rid
        if bi > worst:
            worst, where = bi, f"concat:{bt}"
        out[c["id"]] = {"worst_identity": round(worst, 4),
                        "margin": round(0.70 - worst, 4),
                        "at": where,
                        "score": c["score"], "rank": c.get("rank")}

    args.out.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"screened {len(out)} candidates")
    vals = sorted(out.items(), key=lambda kv: kv[1]["margin"])
    print(f"\n{'内部编号':<34}{'分数':>8}{'最坏':>8}{'余量':>8}  命中处")
    for k, v in vals[:15]:
        print(f"{k.split('__')[-1][:34]:<34}{v['score']:>8.4f}{v['worst_identity']:>8.4f}"
              f"{v['margin']:>+8.4f}  {v['at']}")
    tight = [k for k, v in vals if v["margin"] < 0.10]
    print(f"\n余量 < 0.10 的: {len(tight)} 条")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
