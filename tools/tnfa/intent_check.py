#!/usr/bin/env python3
"""Score every candidate for whether its predicted complex matches design intent.

Rationale
---------
The metric alone cannot tell two very different outcomes apart:

  * the binder lands on the epitope it was designed against -> the high score is
    evidence the generator did what it was asked;
  * the binder lands somewhere else entirely -> the score reflects an interface
    nobody designed, which for a de novo binder is a failure of intent even when
    the number is large.

Run on the top designs, this showed the top scorer engaging its designed epitope
5/5 while several other high scorers contacted unrelated surface patches.

Epitope is taken from the design's name prefix, mapped to the ESMFold2 target
numbering (official 157 aa, index 1..157) via the recorded renumbering table.
"""
from __future__ import annotations

import argparse
import glob
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")

# name prefix -> epitope residues in ESMFold2 target numbering (1..157)
EPITOPES = {
    "rim-1": [1, 2, 3, 4, 6],
    "rim-1-bulk": [1, 2, 3, 4, 6],
    "rim-1-bulk2": [1, 2, 3, 4, 6],
    "face-1": [78, 80, 81, 82, 83, 84, 85],
    "face-2": [98, 99, 100, 102, 103, 104, 105],
    "face-3": [15, 16, 18, 19, 20, 22],
    "groove-1": [86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99],
    # consensus patch found independently by the 5E03 and 9UOI scaffolds
    # (residues contacted by >=4 of 6 designs from two unrelated frameworks)
    "5E03": [23, 24, 25, 26, 27, 45, 46, 47, 90, 133, 135, 138, 139, 140],
    "9UOI": [23, 24, 25, 26, 27, 45, 46, 47, 90, 133, 135, 138, 139, 140],
    "rim-2": [97, 98, 99, 104, 107, 108, 110, 114],   # PDB 102,103,104,109,112,113,115,119 minus 5
    "rim-3": [67, 68, 70, 82, 86, 87, 92],
    "vhh_f2": [98, 99, 100, 102, 103, 104, 105],   # RFdiffusion face-2 hotspots
    "vhh_face3": [15, 16, 18, 19, 20, 22],
}


def epitope_for(name: str) -> list[int] | None:
    # longest prefix match so "rim-1-bulk2" wins over "rim-1"
    for k in sorted(EPITOPES, key=len, reverse=True):
        if name.startswith(k):
            return EPITOPES[k]
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=40)
    ap.add_argument("--out", type=Path, default=ROOT / "evaluations/TNFA/intent_check.json")
    ap.add_argument("--cutoff", type=float, default=4.5)
    args = ap.parse_args()

    spec = importlib.util.spec_from_file_location(
        "cee", ROOT / "tools/tnfa/check_epitope_engagement.py")
    cee = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cee)

    # best monomer score per design
    best = {}
    for f in glob.glob(str(ROOT / "evaluations/TNFA/*/*/result.json")):
        try:
            r = json.loads(Path(f).read_text())
        except Exception:
            continue
        if r.get("target_copies") != 1:
            continue
        n = r["id"]
        if n.startswith(("ctrl_", "control_", "smoke_")):
            continue
        if n not in best or r["ipSAE"]["10"] > best[n][0]:
            best[n] = (r["ipSAE"]["10"], Path(f).parent / "model.pdb")

    rows = []
    for name, (score, model) in sorted(best.items(), key=lambda kv: -kv[1][0])[: args.top]:
        epi = epitope_for(name)
        row = {"id": name, "ipSAE10": round(score, 4), "epitope": epi}
        if epi is None:
            row["intent"] = "unknown_epitope"
            rows.append(row)
            continue
        if not model.exists():
            row["intent"] = "no_model"
            rows.append(row)
            continue
        try:
            r = cee.analyse(model, args.cutoff)
        except Exception as exc:  # noqa: BLE001
            row["intent"] = f"error:{exc}"
            rows.append(row)
            continue
        touched = set()
        for v in r["target_residues_contacted"].values():
            touched |= set(v)
        hit = sorted(touched & set(epi))
        frac = len(hit) / len(epi)
        row.update({
            "requested_contacted": hit,
            "fraction_engaged": round(frac, 3),
            "total_contacts": len(touched),
            "off_epitope": len(touched - set(epi)),
            "intent": ("on_designed_epitope" if frac >= 0.6 else
                       "partial" if frac >= 0.3 else "off_epitope"),
        })
        rows.append(row)

    print(f"{'design':<36} {'score':>7} {'engaged':>8} {'total':>6}  intent")
    for r in rows:
        if "fraction_engaged" in r:
            print(f"{r['id']:<36} {r['ipSAE10']:>7.4f} {r['fraction_engaged']:>8.2f} "
                  f"{r['total_contacts']:>6}  {r['intent']}")
        else:
            print(f"{r['id']:<36} {r['ipSAE10']:>7.4f} {'-':>8} {'-':>6}  {r['intent']}")

    ok = [r for r in rows if r.get("intent") == "on_designed_epitope"]
    print(f"\non designed epitope: {len(ok)}/{len(rows)}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "method": "contact residues of the ESMFold2-predicted complex vs the epitope "
                  "requested at generation time; >=60% engaged counts as on-target",
        "cutoff_A": args.cutoff,
        "rows": rows,
    }, indent=2) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
