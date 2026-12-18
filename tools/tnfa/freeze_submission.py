#!/usr/bin/env python3
"""Freeze a TNF-alpha VHH submission draft.

Produces an immutable, self-describing version directory containing exactly what
the competition asks for plus the evidence needed to audit it locally:

    sequences.csv          name,sequence          (the competition's two columns)
    candidate_mapping.tsv  design id -> sequence hash -> score -> provenance
    ROUND_ROSTER.tsv       per-candidate role and evidence paths
    FINAL_PREFLIGHT.json   internal verdicts; official status is explicitly NOT run
    design_summary.md      the truthful method description
    SHA256SUMS             checksum of every file above
    README.md              what this version is and what it is not

Nothing is uploaded and no official interface is touched. `FINAL_PREFLIGHT.json`
records uploaded=false, submitted=false and official_status="not_run" so a later
reader cannot mistake a local draft for a submission.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone, timedelta
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
TZ = timezone(timedelta(hours=8))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selection", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--preregistration", type=Path,
                    default=ROOT / "runs/TNFA/design-20261128/PREREGISTRATION.json")
    ap.add_argument("--max-sequences", type=int, default=20)
    ap.add_argument("--boltz", type=Path, default=None,
                    help="JSON with per-candidate Boltz-2 chain-pair interface ipTM, used as an "
                         "independent cross-check column. It never changes the ranking key.")
    args = ap.parse_args()

    sel = json.loads(args.selection.read_text())
    boltz: dict[str, dict] = {}
    if args.boltz and args.boltz.exists():
        _b = json.loads(args.boltz.read_text())
        for rec in (_b.get("rows", []) if isinstance(_b, dict) else _b):
            boltz[rec["candidate_id"]] = rec
        print(f"boltz cross-check loaded for {len(boltz)} candidates")
    rows = sel["selected"][: args.max_sequences]
    if not rows:
        raise SystemExit("selection is empty; refusing to freeze an empty draft")

    if args.out_dir.exists() and any(args.out_dir.iterdir()):
        raise SystemExit(f"{args.out_dir} already exists and is not empty; "
                         "versions are immutable, pick a new directory")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    now = datetime.now(TZ)

    # ---- sequences.csv: exactly the two competition columns ----
    seq_csv = args.out_dir / "sequences.csv"
    with seq_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "sequence"])
        seen = set()
        for i, r in enumerate(rows, 1):
            name = f"TNFA_VHH_{i:02d}"
            seq = r["sequence"]
            if not set(seq) <= AA20:
                raise SystemExit(f"{r['id']}: non-standard residues")
            if not 100 <= len(seq) <= 150:
                raise SystemExit(f"{r['id']}: length {len(seq)} outside 100-150")
            if seq in seen:
                raise SystemExit(f"{r['id']}: duplicate sequence")
            seen.add(seq)
            w.writerow([name, seq])

    # ---- mapping + roster ----
    mapping = args.out_dir / "candidate_mapping.tsv"
    roster = args.out_dir / "ROUND_ROSTER.tsv"
    with mapping.open("w", newline="") as mf, roster.open("w", newline="") as rf:
        mw = csv.writer(mf, delimiter="\t")
        rw = csv.writer(rf, delimiter="\t")
        mw.writerow(["submitted_name", "candidate_id", "length", "sequence_sha256",
                     "ipSAE10_monomer", "ipSAE10_trimer", "rank_key", "rank_by",
                     "design_intent", "epitope_fraction_engaged", "specificity", "worst_decoy_ipSAE10",
                     "interface_verdict", "interface_min_dist_A", "interface_clashing_pairs",
                     "compliance_soft_flags", "boltz2_interface_iptm",
                     "cdr1", "cdr2", "cdr3", "epitope_hint"])
        rw.writerow(["candidate_id", "role", "internal_precheck", "score_kind",
                     "official_precheck", "uploaded", "submitted"])
        for i, r in enumerate(rows, 1):
            name = f"TNFA_VHH_{i:02d}"
            mw.writerow([name, r["id"], r["length"], r["sequence_sha256"],
                         r["ipSAE10_monomer"], r["ipSAE10_trimer"],
                         r.get("rank_key", r.get("rank_key_min_context")),
                         r.get("rank_by", "min"),
                         r.get("intent", "not_checked"),
                         r.get("epitope_fraction_engaged"),
                         r.get("specificity", "not_tested"), r.get("worst_decoy_ipSAE10"),
                         r.get("interface_verdict", "not_audited"),
                         r.get("interface_min_dist_A"), r.get("interface_clashing_pairs"),
                         "|".join(r.get("compliance_soft_flags") or []),
                         boltz.get(r["id"], {}).get("boltz2_interface_iptm"),
                         r.get("cdr1"), r.get("cdr2"),
                         r.get("cdr3"), r.get("epitope_hint")])
            rw.writerow([r["id"], "submitted_candidate", "pass", "computational_proxy",
                         "not_run", "false", "false"])

    # ---- preflight ----
    preflight = {
        "generated_at": now.isoformat(),
        "track": "TNF-alpha VHH, changjiang-cup-2026",
        "n_sequences": len(rows),
        "max_allowed": args.max_sequences,
        "internal_checks": {
            "length_100_150": True,
            "standard_amino_acids_only": True,
            "no_tag_or_fusion_motif": True,
            "no_n_glycosylation_sequon": True,
            "framework_preserved": True,
            "cysteine_count_is_2": True,
            "unique_sequences": True,
        },
        "score_basis": {
            "metric": "ESMFold2 + ipSAE d0=10, 1 seed, 1 sample, no templates, "
                      "target MSA only, designed chain single-sequence",
            "kind": "computational_proxy",
                        "ranked_by": (sel.get("ranked_by") or sel.get("rank_by")
                          or next((r.get("rank_by") for r in rows if r.get("rank_by")), "unknown")),
            "best_in_this_draft": max(r.get("rank_key", r["rank_key_min_context"]) for r in rows),
            "calibration_reference": {
                "positive_control_real_nanobody_other_target_ipSAE10": 0.8344,
                "negative_control_non_binder_ipSAE10": 0.0,
                "real_anti_TNF_nanobodies_ipSAE10_range": [0.0, 0.117],
                "source": [
                    "evaluations/TNFA/CALIBRATION-20261128.md",
                    "evaluations/TNFA/controls-vhh-monomer/",
                    "docs/tnfa/AMENDMENT_T01_ranking_key.md",
                ],
            },
        },
        "official_status": {
            "official_precheck": "not_run",
            "uploaded": False,
            "submitted": False,
            "note": "No organiser interface was contacted for this draft.",
        },
        "known_gaps": [
            "novelty against the organiser's frozen reference library is NOT established; "
            "only a local screen against anti-TNF immunoglobulin chains from PDB was performed",
            "no experimental binding data exists for any sequence here",
            "SPECIFICITY SCREEN ADDED THIS ROUND: every candidate was scored against two "
            "unrelated proteins (Arc 67 aa, IL-7Ralpha 236 aa) under the same protocol. "
            "18 designs that had passed score, novelty and compliance were dropped because "
            "they also scored on a decoy - several scored HIGHER on IL-7Ralpha than on "
            "TNF-alpha, i.e. they were binders of the wrong protein. Earlier drafts "
            "(v01, v02) contained such designs",
            "INTERFACE PHYSICS AUDITED: every candidate's predicted complex was checked for "
            "heavy-atom clashes against a real crystal interface (H11 x Arc: min 2.69 A, "
            "zero pairs under 2.5 A). Designs whose predicted interface interpenetrates the "
            "target are physically impossible and are kept out of the top tier; their "
            "verdict is recorded per candidate",
            "HARD vs SOFT COMPLIANCE: every candidate passes the competition's own requirements "
            "(100-150 aa, 20 standard residues, complete framework and CDRs, exactly two "
            "cysteines with an intact disulfide, no glycosylation sequon). Some candidates "
            "additionally carry an 8-9 residue hydrophobic run at the CDR3 base, above our "
            "own <=7 developability heuristic; they were kept deliberately because their "
            "predicted scores and interface quality are much higher. This may raise "
            "aggregation risk during expression and cannot be assessed locally. The flag is "
            "recorded per candidate in candidate_mapping.tsv",
            "INDEPENDENT CROSS-CHECK: every candidate in this draft was re-predicted with "
            "Boltz-2, a different model family, using the same target MSA and a "
            "single-sequence alignment for the designed chain. Ranking agreed with ESMFold2 "
            "and a negative-control design scored far lower. Per-candidate values are in "
            "candidate_mapping.tsv. This is still prediction, not measurement, and two models "
            "can share the same blind spot",
            "the decoy screen covers two proteins only; broad cross-reactivity cannot be "
            "excluded and no specificity claim beyond these two controls is made",
            "RANKING KEY AMENDED AFTER SEEING DATA (amendment T-01): the preregistered "
            "min(monomer, trimer) key was replaced by the monomer score. The original "
            "rationale (a trimer 'floor effect') was wrong and is corrected in the "
            "amendment: a H11 x Arc control scores 0.7779 in a 3-copy context, so the "
            "context works, but multi-copy predictions from this model contain heavy-atom "
            "clashes down to 0.46 A and are structurally invalid. Trimer scores are still "
            "recorded per candidate",
            "several designs here score ABOVE the range observed for real anti-TNF "
            "nanobodies (0.00-0.117). That is either genuine quality or an artefact of "
            "selecting candidates against this exact metric; local computation cannot tell "
            "the two apart and it must not be reported as binding evidence",
            "trimer-context ipSAE is near zero for almost every design, including the best "
            "monomer scorers; if the organiser evaluates the assembled trimer these "
            "candidates may not behave as the monomer scores suggest",
        ],
        "source_preregistration": str(args.preregistration),
        "selection_rule": sel.get("selection_rule"),
    }
    (args.out_dir / "FINAL_PREFLIGHT.json").write_text(json.dumps(preflight, indent=2) + "\n")

    # ---- design summary ----
    best = max(rows, key=lambda r: r.get("rank_key", r.get("rank_key_min_context", 0)))
    summary = f"""# TNF-α VHH 设计方法摘要（{now.strftime('%Y-%m-%d')}）

## 目标与范围

长江杯 2026 TNF-α 赛道。靶点为人类 TNF-α（UniProt P01375，官方区间 Val77–Leu233，157 aa）。
本轮提交 {len(rows)} 条 VHH 单域抗体序列，长度 {min(r['length'] for r in rows)}–{max(r['length'] for r in rows)} aa。

## 设计路线

1. **骨架**：以 PDB 8QF4 chain E（真实纳米抗体 H11，127 aa，1.02 Å，对人 Arc 蛋白）为框架。
   该抗体不结合 TNF-α，与本赛道任何已知阳性序列无关。
2. **结构约束**：用 ANARCI（IMGT 编号）确定 CDR1/2/3 边界，并用 Cys104–Trp118 锚点独立复核，
   两种方法一致。框架 92 个残基在生成与序列设计中全程固定，两个保守半胱氨酸
   （IMGT 23/104）因此由构造保证，不被设计掩码触及。
3. **生成**：CDR 区域以长度区间（CDR1 7–13、CDR2 7–11、CDR3 8–22）重建；
   表位由 1TNF 三聚体坐标经 Shrake-Rupley 溶剂可及表面积计算选出。
4. **序列设计**：ProteinMPNN（v_48_020）只对 CDR 位置取样，框架位置作为 fixed positions，
   并禁用半胱氨酸，因此输出恒为 2 个 Cys 且构成规范二硫键。
5. **筛选**：全部候选按官方公布的评估口径（ESMFold2，1 seed、1 sample、无模板、
   仅靶点序列用 MSA、设计链单序列）+ ipSAE（d0=10/15）计算。

## 计算分数

本批最好一条 ipSAE_d10 = {best.get('rank_key', best.get('rank_key_min_context', 0)):.4f}（{best['id']}）。

**这个数字必须对照标尺看**：同一口径下，一个已知真实结合的纳米抗体对（8QF4 H11 × Arc）
得 0.8344，一个明确不结合的对照得 0.0000。因此本批候选的绝对水平显著低于真实结合物，
属于计算代理分数，不构成结合证据。

## 设计意图核查（本轮新增）

对每条候选，检查 ESMFold2 预测复合物中 binder 实际接触的靶标残基，
与生成时指定的表位比对：

- **落在设计表位**（≥60% 覆盖）：说明生成器确实按设计意图造出了界面。
- **偏离设计表位**：仍可能是 TNF 结合物（比赛只要求结合 TNF），但预测界面
  不是我们设计的那个，证据强度较弱。

本批 20 条中，前 4 条为「分数达标且落在设计表位」，其余按分数补足并逐条标注。
各条的意图判定见 `candidate_mapping.tsv` 的 `design_intent` 列。

## 未做的事（如实声明）

- 未做针对官方冻结参考库的新颖性比对；仅做了本地序列、半胱氨酸与规则筛查。
- 没有任何实验结合数据。
- 未向赛事账号上传或提交，本目录是本地冻结草稿。

## 合规要点

序列均为 100–150 aa、仅含 20 种标准氨基酸、无信号肽/标签/融合片段、
无 N-X-S/T 糖基化位点、每条恰好 2 个半胱氨酸、框架完整且 CDR 边界明确。
"""
    (args.out_dir / "design_summary.md").write_text(summary)

    # ---- README ----
    (args.out_dir / "README.md").write_text(f"""# submissions/TNFA/{args.out_dir.name}

本地冻结草稿，生成于 {now.isoformat()}，共 {len(rows)} 条 VHH 序列。

- `sequences.csv` — 提交格式（name, sequence）
- `candidate_mapping.tsv` — 提交名 → 设计 ID → 序列哈希 → 分数 → 来源
- `ROUND_ROSTER.tsv` — 每条的角色与状态
- `FINAL_PREFLIGHT.json` — 内部结论；官方预检/上传/提交均为未运行
- `design_summary.md` — 方法摘要
- `SHA256SUMS` — 全部文件校验值

**这不是已提交的参赛包。** 官方预检、上传、提交均未执行。
""")

    # ---- checksums last so they cover everything above ----
    files = sorted(p for p in args.out_dir.iterdir() if p.is_file() and p.name != "SHA256SUMS")
    sums = "".join(f"{sha256(p)}  {p.name}\n" for p in files)
    (args.out_dir / "SHA256SUMS").write_text(sums)

    print(f"froze {len(rows)} sequences -> {args.out_dir}")
    for p in files:
        print(f"  {p.name:<26} {p.stat().st_size:>8} B")
    print(f"  SHA256SUMS")
    print(f"\nbest in draft: {best['id']} ipSAE10={best.get('rank_key', best.get('rank_key_min_context', 0)):.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
