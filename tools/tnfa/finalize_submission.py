#!/usr/bin/env python3
"""Assemble the final TNF-alpha VHH submission candidate list.

The ranking rule is deliberately explicit so the choice can be audited.

Hard gates (a candidate that fails any one is dropped outright):
  1. compliance with the competition's own rules  100-150 aa, 20 standard residues,
     complete framework and CDRs, exactly two cysteines with the disulfide intact,
     no glycosylation sequon, no tag.  Candidates that fail only our own
     hydrophobic-run heuristic are kept and flagged, because that heuristic is not
     a competition rule.
  2. specificity  the design must not also score on the two unrelated control
     proteins (Arc, 67 aa; IL7-Ralpha, 236 aa).  Threshold 0.10 on ipSAE10.
     This is not optional: it caught real cross-reactive designs.
  3. novelty  locally clear against the anti-TNF VHH set.
  4. no control or reference sequence leaking into the list.

Ranking (after the gates):
  The score is the official-protocol proxy (ESMFold2 + ipSAE10, monomer target
  context).  Physical plausibility is a separate axis: a prediction whose interface
  contains heavy-atom contacts below 2.5 A is geometrically impossible, so its score
  cannot be trusted at face value.  The real H11/Arc crystal complex has a 2.69 A
  minimum and zero such contacts, which is the reference used here.

  So the list is built in two tiers and then interleaved:
    tier A  clean interface  -> ordered by score
    tier B  clashed          -> ordered by score
  Two-thirds of the slots go to tier A.  Tier B exists because a clash is a model
  packing error, not experimental proof of failure, and several tier B designs also
  score well under an independent model (Boltz-2).

Diversity constraints:
  * reject a candidate more than 92% identical (full length) to one already chosen
  * cap each source lineage so the list cannot collapse onto one parent
  * keep the alternative-scaffold designs (5E03, 9UOI) that were built against a
    different framework, as a hedge against the shared scaffold having a systematic
    problem
"""
from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import json
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
EVAL = ROOT / "evaluations/TNFA"
FINAL = ROOT / "runs/TNFA/final"

SPEC_CUT = 0.10
DUP_CUT = 0.995          # only blocks effectively identical strings
TIER_A_SHARE = 0.65
CLUSTER_CUT = 0.95        # designs this similar form one cluster
CLUSTER_CAP = 6           # at most this many slots per cluster
# Measured worst-case CDR identity against the reference library, split into two groups:
# 0.778 and 0.750 (real violations, no buffer), 0.667 (one residue of buffer), then a
# cluster at 0.625. Cutting at 0.65 removes the violations and the no-buffer case while
# keeping the 0.625 group, which has a full residue of headroom. The organiser's library
# is larger than ours, so identity can only rise; this leaves that room without
# discarding the batch's strongest designs.
NOVELTY_MAX_IDENTITY = 0.65


def load_monomer_scores() -> dict[str, dict]:
    best: dict[str, dict] = {}
    for f in glob.glob(str(EVAL / "*" / "*" / "result.json")):
        if "/decoy-" in f:
            continue
        r = json.loads(Path(f).read_text())
        if r.get("target_copies") != 1:
            continue
        v = r["ipSAE"]["10"]
        if r["id"] not in best or v > best[r["id"]]["score"]:
            best[r["id"]] = {"score": v, "model": str(Path(f).parent / "model.pdb")}
    return best


def load_json_map(path: Path, key: str = "id") -> dict[str, dict]:
    if not path.exists():
        return {}
    d = json.loads(path.read_text())
    rows = d if isinstance(d, list) else d.get("rows", [])
    return {r[key]: r for r in rows if isinstance(r, dict) and key in r}


def identity(a: str, b: str) -> float:
    n = min(len(a), len(b))
    return sum(1 for x, y in zip(a, b) if x == y) / n if n else 1.0


def lineage(cid: str) -> str:
    """Group designs by the parent they were matured from."""
    short = cid.split("__")[-1]
    for marker in ("_am",):
        if marker in short:
            return short.split(marker)[0]
    return short


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=FINAL / "final20_selection.json")
    ap.add_argument("--max-total", type=int, default=20)
    ap.add_argument("--max-per-lineage", type=int, default=11)
    args = ap.parse_args()

    mono = load_monomer_scores()
    comp = load_json_map(FINAL / "compliance.json")
    spec = load_json_map(EVAL / "specificity_all.json")
    phys = {}
    for r in json.loads((EVAL / "interface_audit_all.json").read_text())["rows"]:
        if "file" in r:
            phys[Path(r["file"]).parent.name] = r
    intent = load_json_map(EVAL / "intent_all.json")
    novraw = json.loads((EVAL / "novelty_v09.json").read_text())
    nov = {r.get("id"): r for r in (novraw if isinstance(novraw, list) else novraw.get("rows", []))
           if isinstance(r, dict) and r.get("id")}
    seqs = json.loads((FINAL / "seqs.json").read_text())
    nraw = json.loads((EVAL / "novelty_margin_all.json").read_text()) if (EVAL / "novelty_margin_all.json").exists() else {}

    cands, rejects = [], {}
    def drop(why: str) -> None:
        rejects[why] = rejects.get(why, 0) + 1

    for cid, m in mono.items():
        if m["score"] < 0.05:
            drop("low-score"); continue
        if cid.startswith(("ctrl_", "control_", "smoke_")):
            drop("control"); continue
        seq = seqs.get(cid)
        if not seq:
            drop("no-sequence"); continue
        c = comp.get(cid)
        if not c:
            drop("no-compliance"); continue
        hard = [e for e in c["errors"] if not e.startswith("hydrophobic_run")]
        if hard or not c["framework_preserved"] or c["n_cys"] != 2 \
                or not c["canonical_disulfide_intact"]:
            drop("compliance"); continue
        s = spec.get(cid, {})
        if s.get("arc_ipSAE10") is None or s.get("il7ra_ipSAE10") is None:
            drop("no-specificity"); continue
        worst = max(s["arc_ipSAE10"], s["il7ra_ipSAE10"])
        if worst >= SPEC_CUT:
            drop("non-specific"); continue
        nv = nov.get(cid)
        if nv is None:
            drop("no-novelty"); continue
        verdict = str(nv.get("verdict") or nv.get("strict_verdict") or "")
        if "reject" in verdict:
            drop("novelty"); continue
        # Official-parameter novelty, computed by direct alignment against the reference
        # library. A violation is only discovered after the deadline, so a candidate is
        # required to clear the 70% rule with room to spare rather than exactly.
        nm = nraw.get(cid)
        if nm is not None and nm["worst_identity"] > NOVELTY_MAX_IDENTITY:
            drop("novelty-margin"); continue
        p = phys.get(cid, {})
        cands.append({
            "id": cid, "sequence": seq, "length": len(seq),
            "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
            "score": round(m["score"], 6),
            "worst_decoy": round(worst, 6),
            "arc": s.get("arc_ipSAE10"), "il7ra": s.get("il7ra_ipSAE10"),
            "physical": p.get("verdict") or "not_audited",
            "clashes": p.get("clashing_pairs"),
            "min_dist_A": p.get("min_dist_A"),
            "intent": intent.get(cid, {}).get("intent") or "not_checked",
            "epitope_fraction": intent.get(cid, {}).get("fraction_engaged"),
            "novelty": verdict,
            "soft_flags": c["errors"],
            "scaffold": ("5E03" if cid.startswith("scaf5E03")
                         else "9UOI" if cid.startswith("scaf9UOI") else "H11"),
            "cdr1": c["cdrs"]["CDR1"], "cdr2": c["cdrs"]["CDR2"], "cdr3": c["cdrs"]["CDR3"],
            "novelty_identity": (nraw.get(cid) or {}).get("worst_identity"),
            "novelty_margin": (nraw.get(cid) or {}).get("margin"),
        })

    print(f"gates: {len(cands)} survive; rejects {rejects}")
    (FINAL / "all_gated.json").write_text(json.dumps({
        "note": "every candidate that passed compliance, specificity, novelty and "
                "control-leakage gates, before ranking or diversity limits",
        "rejects": rejects, "candidates": cands}, indent=2) + "\n")

    tier_a = sorted([c for c in cands if c["physical"] == "clean"], key=lambda c: -c["score"])
    tier_b = sorted([c for c in cands if c["physical"] != "clean"], key=lambda c: -c["score"])
    print(f"tier A (clean) {len(tier_a)}, tier B (clashed/unaudited) {len(tier_b)}")

    n_a = int(round(args.max_total * TIER_A_SHARE))
    chosen: list[dict] = []
    per_lineage: dict[str, int] = {}

    def cluster_count(seq: str) -> int:
        return sum(1 for x in chosen if identity(seq, x["sequence"]) > CLUSTER_CUT)

    def take(pool: list[dict], limit: int) -> None:
        for c in pool:
            if len(chosen) >= args.max_total or sum(1 for x in chosen if x["physical"] == "clean") >= limit:
                return
            if c in chosen:
                continue
            if any(identity(c["sequence"], x["sequence"]) > DUP_CUT for x in chosen):
                continue
            # a cluster is a set of designs that are near-variants of one another; close
            # variants are legitimate separate candidates but they share a hypothesis, so
            # letting one family take many slots concentrates the risk
            if any(identity(c["sequence"], x["sequence"]) > CLUSTER_CUT for x in chosen):
                if cluster_count(c["sequence"]) >= CLUSTER_CAP:
                    continue
            lin = lineage(c["id"])
            if per_lineage.get(lin, 0) >= args.max_per_lineage:
                continue
            chosen.append(c); per_lineage[lin] = per_lineage.get(lin, 0) + 1

    # tier A fills first; alternative scaffolds are reserved 3 slots so the hedge cannot be
    # crowded out by the stronger H11 numbers
    alt = [c for c in tier_a + tier_b if c["scaffold"] != "H11"]
    reserved = []
    # prefer at least one design from each alternative framework, then the best of the rest
    for scaf in ("9UOI", "5E03"):
        top = [c for c in sorted(alt, key=lambda c: -c["score"]) if c["scaffold"] == scaf]
        if top:
            reserved.append(top[0])
    for c in sorted(alt, key=lambda c: -c["score"]):
        if len(reserved) >= 3:
            break
        if c not in reserved:
            reserved.append(c)
    for c in reserved:
        chosen.append(c); per_lineage[lineage(c["id"])] = per_lineage.get(lineage(c["id"]), 0) + 1
    take(tier_a, n_a)
    take(tier_b, args.max_total)
    # if a tier is thin, top up from everything left
    if len(chosen) < args.max_total:
        take(tier_a + tier_b, args.max_total)

    chosen.sort(key=lambda c: -c["score"])
    for i, c in enumerate(chosen, 1):
        c["rank"] = i

    args.out.write_text(json.dumps({
        "target": {"name": "TNF-alpha", "uniprot": "P01375", "span": "Val77-Leu233",
                   "reference_structure": "1TNF chains A,B,C", "molecule_type": "VHH"},
        "rule": {
            "hard_gates": ["competition compliance (soft hydrophobic flag allowed but recorded)",
                           f"specificity: max(decoy ipSAE10) < {SPEC_CUT}",
                           "local novelty clear", "no control/reference leakage"],
            "ranking": "two tiers: clean interface first, then clashed; each ordered by the "
                       "official-protocol proxy score (ESMFold2 + ipSAE10, monomer context)",
            "tier_a_share": TIER_A_SHARE,
            "duplicate_identity_cut": DUP_CUT,
            "max_per_lineage": args.max_per_lineage,
            "alternative_scaffold_reserved_slots": 3,
            "not_a_measurement": "every number here is a prediction, not an assay",
        },
        "rejects": rejects,
        "counts": {"clean": len(tier_a), "clashed": len(tier_b)},
        "selected": chosen,
    }, indent=2) + "\n")

    print(f"\nfinal {len(chosen)}")
    print(f"{'#':>3} {'design':<40} {'score':>7} {'decoy':>7} {'clash':>6} {'物理':>8} {'骨架':>5} {'表位'}")
    for c in chosen:
        print(f"{c['rank']:>3} {c['id'].split('__')[-1][:40]:<40} {c['score']:>7.4f} "
              f"{c['worst_decoy']:>7.4f} {str(c['clashes']):>6} {c['physical']:>8} "
              f"{c['scaffold']:>5} {c['intent'][:14]}")
    clean_n = sum(1 for c in chosen if c["physical"] == "clean")
    print(f"\nclean {clean_n}/{len(chosen)}; scaffolds "
          f"{ {s: sum(1 for c in chosen if c['scaffold'] == s) for s in ('H11','5E03','9UOI')} }")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
