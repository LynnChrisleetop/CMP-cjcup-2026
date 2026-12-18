#!/usr/bin/env python3
"""Select the final TNF-alpha VHH set from scored, compliance-checked designs.

Ranking follows the preregistration:
  primary key = min(ipSAE_d10 in the monomer context, ipSAE_d10 in the trimer
                    context) when both exist, otherwise the available context;
  this keeps a design from looking good only under one reading of "the target
  sequence".

Hard gates and diversity limits are applied after ranking, so a high-scoring but
non-compliant sequence can never take a slot.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from itertools import combinations
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")


def load_results(dirs: list[Path]) -> dict[str, list[dict]]:
    """Collect every result.json, grouped by design id (a design may have several
    contexts/seeds)."""
    out: dict[str, list[dict]] = {}
    for d in dirs:
        for f in d.glob("*/result.json"):
            try:
                r = json.loads(f.read_text())
            except Exception:
                continue
            out.setdefault(r["id"], []).append(r)
    return out


def best_for_context(rows: list[dict], copies: int, metric: str = "10") -> float | None:
    vals = [r["ipSAE"][metric] for r in rows if r.get("target_copies") == copies]
    return max(vals) if vals else None


def cdr_identity(a: str, b: str) -> float:
    """Crude identity over the shorter string, enough to stop near-duplicates."""
    n = min(len(a), len(b))
    if n == 0:
        return 0.0
    return sum(1 for x, y in zip(a, b) if x == y) / n


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval-dirs", nargs="+", type=Path, required=True)
    ap.add_argument("--compliance", nargs="+", type=Path, required=True)
    ap.add_argument("--binders", nargs="+", type=Path, required=True, help="binders JSON per source")
    ap.add_argument("--template", type=Path, default=ROOT / "vendor/tnfa-vhh/scaffold/vhh_template.json")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--max-total", type=int, default=20)
    ap.add_argument("--max-per-epitope", type=int, default=6)
    ap.add_argument("--max-cdr3-identity", type=float, default=0.85)
    ap.add_argument("--novelty", type=Path, default=None,
                    help="local novelty screen JSON; anything not 'clear_locally' is excluded")
    ap.add_argument("--allow-zero-score", action="store_true",
                    help="keep designs whose best score is exactly 0")
    ap.add_argument("--rank-by", choices=["min", "monomer", "trimer"], default="min",
                    help="ranking key. 'min' is the original preregistered key; "
                         "'monomer' implements amendment T-01, which replaced it after the "
                         "trimer context was shown to score real anti-TNF nanobodies at 0 too "
                         "(a floor effect: the key cannot discriminate). Trimer scores are "
                         "still recorded either way.")
    ap.add_argument("--intent", type=Path, default=None,
                    help="design-intent check JSON. Designs whose predicted complex engages "
                         "the epitope they were built against rank ahead of equally-scoring "
                         "designs that bind elsewhere.")
    ap.add_argument("--specificity", type=Path, default=None,
                    help="decoy-target scores JSON. A candidate that also scores on an "
                         "unrelated protein is not a TNF-specific binder regardless of its "
                         "TNF score, so it is excluded above --decoy-exclude.")
    ap.add_argument("--decoy-exclude", type=float, default=0.10)
    ap.add_argument("--decoy-flag", type=float, default=0.05)
    ap.add_argument("--interface", type=Path, default=None,
                    help="interface physics audit JSON. A predicted interface with heavy-atom "
                         "clashes is physically impossible, so such designs never enter the "
                         "top tier even when they score well.")
    ap.add_argument("--max-full-identity", type=float, default=0.92,
                    help="reject a candidate whose full-length identity to an already-selected "
                         "design exceeds this. All designs share the 8QF4/H11 framework, so the "
                         "baseline is ~0.72; anything near 1.0 is a near-duplicate that wastes a "
                         "slot without adding portfolio diversity.")
    ap.add_argument("--soft-ok", default="hydrophobic_run",
                    help="comma-separated prefixes of compliance errors treated as disclosed "
                         "developability flags rather than hard failures. These are our own "
                         "heuristics, not competition rules, and every candidate carrying one "
                         "is recorded per-candidate (decision D-TNFA-10).")
    args = ap.parse_args()

    soft = tuple(s.strip() for s in args.soft_ok.split(",") if s.strip())

    # design intent: does the predicted complex sit on the epitope we asked for?
    intent: dict[str, dict] = {}
    if args.intent and args.intent.exists():
        for row in json.loads(args.intent.read_text()).get("rows", []):
            intent[row["id"]] = row
        n_on = sum(1 for v in intent.values() if v.get("intent") == "on_designed_epitope")
        print(f"intent check loaded: {n_on} on-epitope of {len(intent)}")
    # specificity: a candidate that also forms an interface against an unrelated
    # protein is not a TNF-specific binder. This is the control that caught a
    # candidate scoring HIGHER on IL-7Ralpha than on TNF-alpha.
    decoy: dict[str, float] = {}
    if args.specificity and args.specificity.exists():
        for row in json.loads(args.specificity.read_text()).get("rows", []):
            vals = [v for k, v in row.items()
                    if k.endswith("_ipSAE10") and not k.startswith("tnf") and v is not None]
            if vals:
                decoy[row["id"]] = max(vals)
        print(f"specificity data loaded for {len(decoy)} designs")

    # interface physics: a predicted complex with heavy-atom clashes cannot represent a
    # real interface, so it must not occupy the top tier on the strength of its score
    physics: dict[str, dict] = {}
    if args.interface and args.interface.exists():
        for row in json.loads(args.interface.read_text()).get("rows", []):
            if "error" not in row:
                physics[Path(row["file"]).parent.name] = row
        n_clean = sum(1 for v in physics.values() if v.get("verdict") == "clean")
        print(f"interface audit loaded: {n_clean} clean of {len(physics)}")

    # tier used only to order equally-relevant candidates, never to inflate a score
    INTENT_TIER = {"on_designed_epitope": 2, "partial": 1, "off_epitope": 0}

    tmpl = json.loads(args.template.read_text())
    cdrs_t = tmpl["cdrs"]

    # sequences
    seqs: dict[str, str] = {}
    for p in args.binders:
        seqs.update(json.loads(p.read_text()))

    # compliance. A record whose only errors fall in --soft-ok is kept but flagged:
    # those checks are our own developability heuristics, not competition rules, and
    # the flag travels with the candidate into the submission mapping.
    ok: dict[str, dict] = {}
    soft_flagged: dict[str, list[str]] = {}
    hard_rejected: list[tuple[str, list[str]]] = []
    for p in args.compliance:
        for rec in json.loads(p.read_text()):
            errs = rec.get("errors") or []
            if rec.get("passes_internal_precheck"):
                ok[rec["id"]] = rec
            elif errs and all(any(e.startswith(s) for s in soft) for e in errs):
                ok[rec["id"]] = rec
                soft_flagged[rec["id"]] = errs
            elif errs:
                hard_rejected.append((rec["id"], errs))
    if soft_flagged:
        print(f"compliance: {len(soft_flagged)} designs kept with a disclosed soft flag "
              f"({', '.join(soft)}); {len(hard_rejected)} rejected on hard errors")

    results = load_results(args.eval_dirs)

    # local novelty verdicts: a design flagged by the strict per-CDR reading must
    # never take a slot, regardless of its score
    novelty_ok: set[str] | None = None
    novelty_status: dict[str, str] = {}
    if args.novelty and args.novelty.exists():
        for row in json.loads(args.novelty.read_text()).get("rows", []):
            novelty_status[row["id"]] = row.get("verdict", "unknown")
        novelty_ok = {k for k, v in novelty_status.items() if v == "clear_locally"}
        print(f"novelty screen loaded: {len(novelty_ok)} locally clear, "
              f"{sum(1 for v in novelty_status.values() if v != 'clear_locally')} flagged")

    rows = []
    excluded_novelty = 0
    excluded_zero = 0
    excluded_control = 0
    excluded_nonspecific = 0
    # Reject anything that is not our own de novo design. The real anti-TNF
    # nanobodies used for calibration live in the same evaluation trees, and
    # submitting one would break the "must be designed from scratch" rule, so the
    # exclusion is by name prefix and is unconditional.
    CONTROL_PREFIXES = ("ctrl_", "control_", "smoke_")
    for name, reps in results.items():
        if name.startswith(CONTROL_PREFIXES):
            excluded_control += 1
            continue
        if name not in ok or name not in seqs:
            continue
        if novelty_ok is not None and name not in novelty_ok:
            excluded_novelty += 1
            continue
        # specificity gate: a high decoy score disqualifies regardless of the TNF score
        worst_decoy = decoy.get(name)
        if worst_decoy is not None and worst_decoy >= args.decoy_exclude:
            excluded_nonspecific += 1
            continue
        seq = seqs[name]
        mono = best_for_context(reps, 1)
        tri = best_for_context(reps, 3)
        keys = [v for v in (mono, tri) if v is not None]
        if not keys:
            continue
        # rank key selection: amendment T-01 defaults the pipeline to the monomer
        # score, but both contexts stay in the record either way.
        if args.rank_by == "monomer":
            rank = mono if mono is not None else 0.0
        elif args.rank_by == "trimer":
            rank = tri if tri is not None else 0.0
        else:
            rank = min(keys)
        if rank == 0 and not args.allow_zero_score:
            excluded_zero += 1
            continue
        rec = ok[name]
        cdrs = rec.get("cdrs") or {}
        rows.append({
            "id": name,
            "sequence": seq,
            "length": len(seq),
            "contexts_available": [1 if mono is not None else None, 3 if tri is not None else None],
            "ipSAE10_monomer": mono,
            "ipSAE10_trimer": tri,
            "rank_key": round(rank, 6),
            "rank_by": args.rank_by,
            "rank_key_min_context": round(min(keys), 6),
            "rank_key_max_context": round(max(keys), 6),
            "intent": intent.get(name, {}).get("intent", "not_checked"),
            "epitope_fraction_engaged": intent.get(name, {}).get("fraction_engaged"),
            "worst_decoy_ipSAE10": worst_decoy,
            "specificity": ("not_tested" if worst_decoy is None else
                            "specific" if worst_decoy < args.decoy_flag else "flagged"),
            "compliance_soft_flags": soft_flagged.get(name, []),
            "interface_verdict": physics.get(name, {}).get("verdict", "not_audited"),
            "interface_min_dist_A": physics.get(name, {}).get("min_dist_A"),
            "interface_clashing_pairs": physics.get(name, {}).get("clashing_pairs"),
            "cdr1": cdrs.get("CDR1"),
            "cdr2": cdrs.get("CDR2"),
            "cdr3": cdrs.get("CDR3"),
            "novelty_verdict": novelty_status.get(name, "not_screened"),
            "epitope_hint": name.split("_run__")[0] if "_run__" in name else name.split("__")[0],
            "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
        })
    print(f"excluded by novelty screen: {excluded_novelty}; excluded as zero-score: {excluded_zero}; "
          f"excluded as control/reference sequences: {excluded_control}; "
          f"excluded as non-specific (decoy >= {args.decoy_exclude}): {excluded_nonspecific}")

    # Ordering: designs whose predicted interface is the one we designed for AND
    # which scored meaningfully come first; everything else follows by score.
    #
    # This is not a claim that off-epitope designs cannot bind TNF (the competition
    # only asks for a TNF binder, and a binder at another site would still count).
    # It is a statement about evidence: an interface at the intended site, built
    # deliberately and reproduced by the scorer, is far less likely to be an
    # artefact than a small incidental contact patch at an unintended site.
    STRONG_SCORE = 0.10
    def strong(r) -> int:
        """Top tier: high score, built for the right epitope, physically possible."""
        return int(r.get("intent") == "on_designed_epitope"
                   and (r.get("rank_key") or 0) >= STRONG_SCORE
                   and r.get("interface_verdict") != "clashed")

    rows.sort(key=lambda r: (-strong(r), -r["rank_key"]))
    print(f"rank_by={args.rank_by}; eligible designs: {len(rows)}")
    n_strong = sum(strong(r) for r in rows)
    print(f"  strong (on designed epitope and score >= {STRONG_SCORE}): {n_strong}")
    for r in rows[:12]:
        print(f"  {r['id']:<40} rank={r['rank_key']:.4f} intent={r.get('intent')} "
              f"mono={r['ipSAE10_monomer']} tri={r['ipSAE10_trimer']}")

    selected, per_epi = [], {}
    for r in rows:
        if len(selected) >= args.max_total:
            break
        epi = r["epitope_hint"]
        if per_epi.get(epi, 0) >= args.max_per_epitope:
            continue
        # near-duplicate guard: identity is measured over the aligned prefix
        seq = r["sequence"]
        dup = None
        for chosen in selected:
            other = chosen["sequence"]
            n = min(len(seq), len(other))
            if n and sum(1 for a, b in zip(seq, other) if a == b) / n > args.max_full_identity:
                dup = chosen["id"]
                break
        if dup:
            continue
        too_similar = False
        for s in selected:
            if r["cdr3"] and s["cdr3"] and cdr_identity(r["cdr3"], s["cdr3"]) > args.max_cdr3_identity:
                too_similar = True
                break
        if too_similar:
            continue
        selected.append(r)
        per_epi[epi] = per_epi.get(epi, 0) + 1

    payload = {
        "n_eligible": len(rows),
        "n_selected": len(selected),
        "ranked_by": args.rank_by,
        "selection_rule": (
            f"rank by {args.rank_by}-context ipSAE_d10 (amendment T-01) with designs whose "
            f"predicted complex engages the designed epitope and score >= 0.10 placed first; "
            f"gates: internal compliance pass, local novelty clear, "
            f"max decoy-target ipSAE < {args.decoy_exclude}, "
            f"<= {args.max_per_epitope} per epitope, CDR3 identity <= {args.max_cdr3_identity}"
        ),
        "gates_applied": {
            "compliance": "check_vhh_compliance.py passes_internal_precheck; errors matching "
                          f"the soft list {soft} are kept as disclosed developability flags",
            "novelty": "local screen vs anti-TNF chains from PDB; 'clear_locally' required",
            "specificity": f"decoy targets arc(67aa) and il7ra(236aa); >= {args.decoy_exclude} excluded",
            "design_intent": "epitope engagement >= 60% ranks first when score >= 0.10",
        },
        "score_kind": "computational_proxy",
        "selected": selected,
        "not_selected_sample": rows[args.max_total: args.max_total + 20],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nselected {len(selected)} -> {args.out}")
    for i, r in enumerate(selected, 1):
        print(f"  {i:>2}. {r['id']:<40} rank={r['rank_key']:.4f} len={r['length']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
