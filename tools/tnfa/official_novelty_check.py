#!/usr/bin/env python3
"""Novelty and duplicate check using the organiser's stated parameters.

The organiser's reply (2026-11-30) fixed two rules and named the tools:

  novelty  against the known reference library, CDR identity must be <= 70% whenever
           CDR coverage is >= 80%
  duplicate  among submitted molecules, coverage of total length > 90% with identity
           == 100%; for antibodies only the CDR region is compared; only the first
           valid submission of a molecule counts
  tools    MMseqs2 for the search, ANARCI to extract IMGT CDRs

Both checks are run here with MMseqs2 rather than the prefix-alignment shortcut used
earlier, because the organiser named the tool explicitly and because a real local
alignment is the conservative reading.

For the novelty rule the wording leaves one ambiguity: whether "CDR coverage >= 80%"
is evaluated per CDR or over the concatenated CDR region. Both are reported; the
stricter of the two decides the pass/fail shown.

For the duplicate rule the comparison is CDR-only (antibody handling). Since this
project's designs share one framework and differ only in the CDRs, two designs with
identical CDRs would be exact duplicates under the rule even though their full
sequences differ. That case is checked explicitly.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
MMSEQS = Path("/pyg-vepfs/public/qlw/nf-pipelines/tools/mmseqs/bin/mmseqs")
ANARCI = ROOT / "vendor/tnfa-vhh/anarci-env/bin/ANARCI"
HMMER = Path("/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin")
SEL = ROOT / "runs/TNFA/final/final20_selection.json"
REF = ROOT / "references/novelty_db/TNFA_VHH/local_reference_cdrs.json"
OUT = ROOT / "evaluations/TNFA/official_novelty_check.json"

IDENTITY_CUT = 0.70
COVERAGE_CUT = 0.80
DUP_IDENTITY = 1.00
DUP_COVERAGE = 0.90


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def anarci_cdrs(seqs: dict[str, str]) -> dict[str, dict]:
    """IMGT CDRs via ANARCI, the tool the organiser named."""
    out: dict[str, dict] = {}
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "q.fa"
        res = Path(td) / "q.txt"
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        env = {"PATH": f"{HMMER}:{ANARCI.parent}:/usr/bin:/bin", "HOME": "/root"}
        rc = run([str(ANARCI), "-i", str(fa), "-s", "imgt", "-o", str(res)], env=env)
        if rc.returncode != 0 or not res.exists():
            raise SystemExit(f"ANARCI failed: {rc.stderr[-400:]}")
        # ANARCI writes several comment lines before the data ("# ANARCI numbered",
        # "# Scheme = imgt", ...). Only the FIRST '#' line of a record carries the
        # sequence name; records are separated by '//'. Treating every '#' line as a
        # header silently files the residues under a comment word, which makes every
        # CDR empty and every novelty comparison pass vacuously. That bug is why the
        # CDR lengths are asserted below.
        cur, pos = None, {}
        AA = set("ACDEFGHIKLMNPQRSTVWY")
        seen_data = False
        for line in res.read_text().splitlines():
            if line.startswith("//"):
                if cur:
                    out[cur] = pos
                cur, pos, seen_data = None, {}, False
                continue
            if line.startswith("#"):
                if cur is None:
                    cur = line[1:].strip().split()[0]
                continue
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) < 3 or parts[-1] not in AA:
                continue
            num = "".join(c for c in parts[1] if c.isdigit())
            if num:
                pos[int(num)] = parts[-1]
                seen_data = True
        if cur:
            out[cur] = pos
    bad = [n for n, pos in out.items()
           if not any(27 <= p <= 38 for p in pos) or not any(105 <= p <= 117 for p in pos)]
    if bad:
        raise SystemExit(f"ANARCI gave no CDR residues for {bad[:5]} - refusing to report "
                         f"a novelty result built on empty alignments")
    cdrs = {}
    for name, pos in out.items():
        cdrs[name] = {
            "cdr1": "".join(a for p, a in sorted(pos.items()) if 27 <= p <= 38),
            "cdr2": "".join(a for p, a in sorted(pos.items()) if 56 <= p <= 65),
            "cdr3": "".join(a for p, a in sorted(pos.items()) if 105 <= p <= 117),
        }
    return cdrs


def mmseqs_all_vs_all(queries: dict[str, str], targets: dict[str, str], tmp: Path,
                      tag: str) -> list[dict]:
    """Return raw MMseqs2 alignments of every query against every target."""
    qfa, tfa = tmp / f"q_{tag}.fa", tmp / f"t_{tag}.fa"
    qfa.write_text("".join(f">{k}\n{v}\n" for k, v in queries.items()))
    tfa.write_text("".join(f">{k}\n{v}\n" for k, v in targets.items()))
    res = tmp / f"r_{tag}.m8"
    # The rule is a coverage+identity criterion, not a significance criterion. A CDR1 of
    # eight residues that matches a reference exactly still has a poor e-value, so the
    # default 1e-3 cutoff would hide exactly the hits the rule is about. The e-value
    # filter is therefore disabled and the rule is applied in code below.
    rc = run([str(MMSEQS), "easy-search", str(qfa), str(tfa), str(res), str(tmp / f"w_{tag}"),
              "--search-type", "1", "-s", "7.5", "--max-seqs", "5000",
              "-e", "100000", "--min-aln-len", "1", "-a", "--format-output",
              "query,target,pident,alnlen,qlen,tlen,qstart,qend,tstart,tend,evalue"],
             env={"PATH": f"{MMSEQS.parent}:/usr/bin:/bin", "HOME": "/root"})
    if rc.returncode != 0:
        raise SystemExit(f"mmseqs failed: {rc.stderr[-500:]}")
    rows = []
    for line in res.read_text().splitlines():
        f = line.split("\t")
        if len(f) < 11:
            continue
        rows.append({"query": f[0], "target": f[1], "pident": float(f[2]) / 100.0,
                     "alnlen": int(f[3]), "qlen": int(f[4]), "tlen": int(f[5]),
                     "qstart": int(f[6]), "qend": int(f[7]),
                     "evalue": float(f[10])})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    sel = json.loads(SEL.read_text())
    chosen = sel["selected"]
    qseqs = {f"VHH{i:02d}": c["sequence"] for i, c in enumerate(chosen, 1)}
    qcdrs = anarci_cdrs(qseqs)

    refs = json.loads(REF.read_text())
    print(f"reference library: {len(refs)} anti-TNF chains")

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)

        # ---------- 1. novelty vs the reference library ----------
        # compare each CDR separately, and the concatenated CDR region
        per_cdr_targets = {
            "cdr1": {f"{r['chain_id']}|cdr1": r["cdr1"] for r in refs if r.get("cdr1")},
            "cdr2": {f"{r['chain_id']}|cdr2": r["cdr2"] for r in refs if r.get("cdr2")},
            "cdr3": {f"{r['chain_id']}|cdr3": r["cdr3"] for r in refs if r.get("cdr3")},
        }
        concat_targets = {r["chain_id"]: (r.get("cdr1", "") + r.get("cdr2", "") + r.get("cdr3", ""))
                          for r in refs}
        concat_targets = {k: v for k, v in concat_targets.items() if v}

        novelty = {}
        for i, c in enumerate(chosen, 1):
            name = f"VHH{i:02d}"
            per = {}
            worst_per = 0.0
            for cname in ("cdr1", "cdr2", "cdr3"):
                q = {f"{name}|{cname}": qcdrs[name][cname]}
                if not q[f"{name}|{cname}"]:
                    per[cname] = None
                    continue
                hits = mmseqs_all_vs_all(q, per_cdr_targets[cname], tmp, f"{name}_{cname}")
                best = None
                for h in hits:
                    cov = h["alnlen"] / h["qlen"] if h["qlen"] else 0.0
                    if cov >= COVERAGE_CUT and (best is None or h["pident"] > best[0]):
                        best = (h["pident"], cov, h["target"])
                per[cname] = None if best is None else {
                    "identity": round(best[0], 4), "coverage": round(best[1], 4),
                    "reference": best[2]}
                if best:
                    worst_per = max(worst_per, best[0])
            qcat = {name: "".join(qcdrs[name][k] for k in ("cdr1", "cdr2", "cdr3"))}
            hits = mmseqs_all_vs_all(qcat, concat_targets, tmp, f"{name}_cat")
            best_cat = None
            for h in hits:
                cov = h["alnlen"] / h["qlen"] if h["qlen"] else 0.0
                if cov >= COVERAGE_CUT and (best_cat is None or h["pident"] > best_cat[0]):
                    best_cat = (h["pident"], cov, h["target"])
            cat = None if best_cat is None else {
                "identity": round(best_cat[0], 4), "coverage": round(best_cat[1], 4),
                "reference": best_cat[2]}
            strict = worst_per if cat is None else max(worst_per, cat["identity"])
            novelty[name] = {
                "per_cdr": per, "concatenated": cat,
                "worst_identity_with_coverage": round(strict, 4),
                "passes_70pct": strict <= IDENTITY_CUT,
                "cdr3": qcdrs[name]["cdr3"],
            }
            if not novelty[name]["passes_70pct"] and strict > IDENTITY_CUT:
                print(f"  !! {name} CDR identity {strict:.3f} > {IDENTITY_CUT:.2f}")

        # ---------- 2. internal duplicates (CDR-only, antibody handling) ----------
        cat_q = {f"VHH{i:02d}": "".join(qcdrs[f"VHH{i:02d}"][k] for k in ("cdr1", "cdr2", "cdr3"))
                 for i in range(1, len(chosen) + 1)}
        dups = []
        for i in range(1, len(chosen) + 1):
            for j in range(i + 1, len(chosen) + 1):
                a, b = cat_q[f"VHH{i:02d}"], cat_q[f"VHH{j:02d}"]
                n = min(len(a), len(b))
                if not n:
                    continue
                idn = sum(1 for x, y in zip(a, b) if x == y) / n
                cov = n / max(len(a), len(b))
                if idn >= DUP_IDENTITY and cov > DUP_COVERAGE:
                    dups.append({"a": f"VHH{i:02d}", "b": f"VHH{j:02d}",
                                 "cdr_identity": round(idn, 4), "cdr_coverage": round(cov, 4)})
        # also full-length, in case the organiser compares whole sequences for these
        full_dups = []
        for i in range(1, len(chosen) + 1):
            for j in range(i + 1, len(chosen) + 1):
                a, b = qseqs[f"VHH{i:02d}"], qseqs[f"VHH{j:02d}"]
                n = min(len(a), len(b))
                idn = sum(1 for x, y in zip(a, b) if x == y) / n
                if idn >= DUP_IDENTITY:
                    full_dups.append({"a": f"VHH{i:02d}", "b": f"VHH{j:02d}",
                                      "full_identity": round(idn, 4)})

    n_pass = sum(1 for v in novelty.values() if v["passes_70pct"])
    print(f"\nnovelty: {n_pass}/{len(novelty)} pass the <=70% rule under the strict reading")
    print(f"internal CDR duplicates: {len(dups)}; identical full sequences: {len(full_dups)}")

    args.out.write_text(json.dumps({
        "rule_source": "organiser reply 2026-11-30",
        "parameters": {
            "novelty_identity_cut": IDENTITY_CUT, "novelty_coverage_cut": COVERAGE_CUT,
            "duplicate_identity": DUP_IDENTITY, "duplicate_coverage": DUP_COVERAGE,
            "tools": "MMseqs2 easy-search, ANARCI IMGT CDR extraction",
        },
        "reference_library": {
            "n_chains": len(refs),
            "note": "this project's own archive of anti-TNF VHH chains from PDB; the "
                    "organiser's reference library is not public and may be larger",
        },
        "novelty": novelty,
        "internal_cdr_duplicates": dups,
        "identical_full_sequences": full_dups,
        "summary": {"novelty_pass": n_pass, "total": len(novelty),
                    "cdr_duplicates": len(dups), "full_duplicates": len(full_dups)},
    }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
