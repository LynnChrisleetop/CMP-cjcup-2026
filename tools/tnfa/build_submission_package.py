#!/usr/bin/env python3
"""Write the TNF-alpha VHH submission package from the ranked selection.

Produces the two things the rules ask for (a sequence CSV and a design-method
summary) plus the internal traceability files this project keeps for every round.

Important honesty constraints baked into the output:
  * every score is a computational proxy, never a measurement
  * upload/submission flags stay false; this script never contacts the organiser
  * the official CSV template columns were never obtained, so the CSV is written in a
    plain self-describing form and the README says so explicitly rather than implying
    it matches a template we do not have
  * limitations that could mislead a reader are written into the summary, not omitted
"""
from __future__ import annotations

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
SEL = ROOT / "runs/TNFA/final/final20_selection.json"
EVAL = ROOT / "evaluations/TNFA"
OUT = ROOT / "submissions/TNFA/20261130_final"
PREFIX = "TNFA-VHH"


def read_ipsae_directions(tbl: Path, binder: str) -> tuple:
    """Return (binder->target, target->binder, max) ipSAE from the pinned ipSAE table.

    The table carries three row types per chain pair: 'asym' in each direction and one
    'max' row holding the larger of the two. This project ranks on the 'max' row, so both
    directional values are recorded and disclosed: the official convention for direction
    was never confirmed, and on these designs the two differ by 0.014 on average.
    """
    ab = ba = mx = None
    if not tbl.exists():
        return (None, None, None)
    for line in tbl.read_text().splitlines():
        v = line.split()
        if len(v) < 7 or v[0] not in "ABCDEFGH" or v[1] not in "ABCDEFGH":
            continue
        try:
            val = float(v[5])
        except ValueError:
            continue
        if v[4] == "asym":
            if v[0] == binder:
                ab = val
            else:
                ba = val
        elif v[4] == "max":
            mx = val
    return (ab, ba, mx)


def load_boltz(chosen: list[dict]) -> dict[int, float]:
    """Chain-pair interface ipTM from every Boltz-2 run so far, keyed by rank.

    The score for a given sequence can come from any earlier round: this project ran
    Boltz-2 on successive candidate batches, and a design that survives into the final
    list keeps whatever independent check it already had. Newly promoted designs were
    re-run in out_final. Values are matched first on the exact tag, then on the design's
    short name.
    """
    base = ROOT / "runs/TNFA/boltz_crossval"
    by_tag: dict[str, float] = {}
    by_short: dict[str, float] = {}
    for p in base.glob("out*/**/confidence_*.json"):
        d = json.loads(p.read_text())
        ab = (d.get("pair_chains_iptm") or {}).get("0", {}).get("1")
        if ab is None:
            continue
        tag = p.stem.replace("confidence_", "").replace("_model_0", "")
        val = float(ab)
        by_tag[tag] = max(by_tag.get(tag, 0.0), val)
        short = tag.split("_", 1)[-1]
        by_short[short] = max(by_short.get(short, 0.0), val)
    out: dict[int, float] = {}
    for c in chosen:
        tag = f"fin_{c['rank']:02d}"
        short = c["id"].split("__")[-1]
        if tag in by_tag:
            out[c["rank"]] = round(by_tag[tag], 4)
        elif short in by_short:
            out[c["rank"]] = round(by_short[short], 4)
    return out


def main() -> int:
    d = json.loads(SEL.read_text())
    chosen = d["selected"]
    OUT.mkdir(parents=True, exist_ok=True)
    boltz = load_boltz(chosen)
    novmargin = {}
    _nm = ROOT / "evaluations/TNFA/novelty_margin_all.json"
    if _nm.exists():
        novmargin = json.loads(_nm.read_text())

    names = [f"{PREFIX}-{i:02d}" for i in range(1, len(chosen) + 1)]

    # attach the two ipSAE directions so the mapping can show what the max row hides
    import glob as _glob
    _dirs: dict[str, tuple] = {}
    for _f in _glob.glob(str(ROOT / "evaluations/TNFA/*/*/result.json")):
        if "/decoy-" in _f:
            continue
        _r = json.loads(Path(_f).read_text())
        if _r.get("target_copies") != 1:
            continue
        _d = Path(_f).parent
        if not (_d / "model_10_15.txt").exists():
            continue
        _prev = _dirs.get(_r["id"])
        if _prev is None or (_r["ipSAE"]["10"] > (_prev[3] or 0)):
            _ab, _ba, _mx = read_ipsae_directions(_d / "model_10_15.txt", _r.get("binder_chain", "B"))
            _dirs[_r["id"]] = (_ab, _ba, _mx, _r["ipSAE"]["10"])
    for _c in chosen:
        _v = _dirs.get(_c["id"])
        if _v:
            _c["ipsae_b2t"] = "" if _v[0] is None else round(_v[0], 4)
            _c["ipsae_t2b"] = "" if _v[1] is None else round(_v[1], 4)

    # ---- sequences.csv : the primary artefact --------------------------------
    with (OUT / "sequences.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["index", "name", "sequence", "length"])
        for i, (c, n) in enumerate(zip(chosen, names), 1):
            w.writerow([i, n, c["sequence"], c["length"]])

    # ---- sequences.fasta : the same content, in case the upload form wants FASTA
    (OUT / "sequences.fasta").write_text(
        "".join(f">{n}\n{c['sequence']}\n" for c, n in zip(chosen, names)))

    # ---- candidate_mapping.tsv : why each sequence is here --------------------
    cols = ["submitted_name", "internal_id", "rank", "length", "ipSAE10_proxy",
            "boltz2_interface_iptm", "worst_decoy_ipSAE10", "decoy_arc", "decoy_il7ra",
            "interface_verdict", "interface_clashing_pairs", "interface_min_dist_A",
            "ipsae10_binder_to_target", "ipsae10_target_to_binder", "ipsae10_pae_dist",
            "design_intent", "epitope_fraction_engaged", "novelty_verdict", "novelty_max_cdr_identity", "novelty_margin", "scaffold",
            "compliance_soft_flags", "cdr1", "cdr2", "cdr3", "sequence_sha256"]
    with (OUT / "candidate_mapping.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for c, n in zip(chosen, names):
            w.writerow([
                n, c["id"], c["rank"], c["length"], f"{c['score']:.4f}",
                boltz.get(c["rank"], ""), f"{c['worst_decoy']:.4f}",
                c.get("arc", ""), c.get("il7ra", ""),
                c["physical"], c.get("clashes", ""), c.get("min_dist_A", ""),
                c.get("ipsae_b2t", ""), c.get("ipsae_t2b", ""), "10 / 15",
                c["intent"], c.get("epitope_fraction", ""),
                c["novelty"],
                (novmargin.get(c["id"]) or {}).get("worst_identity", ""),
                (novmargin.get(c["id"]) or {}).get("margin", ""),
                c["scaffold"],
                "|".join(c["soft_flags"]), c["cdr1"], c["cdr2"], c["cdr3"],
                c["sequence_sha256"],
            ])

    n_clean = sum(1 for c in chosen if c["physical"] == "clean")
    scaf = {s: sum(1 for c in chosen if c["scaffold"] == s) for s in ("H11", "5E03", "9UOI")}
    best = max(c["score"] for c in chosen)
    n_soft = sum(1 for c in chosen if c["soft_flags"])
    n_boltz = len([1 for c in chosen if c["rank"] in boltz])
    n_epi = sum(1 for c in chosen if c["intent"] == "on_designed_epitope")

    # ---- design_summary.md : the method summary the rules require ------------
    (OUT / "design_summary.md").write_text(f"""# TNF-α VHH 设计方法摘要

- **赛道**：靶点二 TNF-α，分子类型 VHH
- **靶点定义**：UniProt P01375，Val77–Leu233（157 aa），参考结构 1TNF chains A/B/C
- **提交条数**：{len(chosen)}（上限 20）
- **生成日期**：2026-11-30

## 1. 设计流程

### 1.1 表位选择

从 1TNF 三聚体出发，用 Shrake–Rupley 数值法逐残基计算真实溶剂可及性，
把"可被外部 binder 接触到"与"暴露且与相邻亚基接触"两类残基分开，
得到 face-1/2/3（单亚基暴露面）与 rim-1（暴露且位于亚基间边缘）等候选表位。
最终主攻 **rim-1 = 1TNF 残基 6,7,8,9,11**（重编号后 1,2,3,4,6），
因为它只有 5 个残基、集中在一处，对生成器的约束足够紧而不会迫使 binder 铺开。

### 1.2 从头生成

用 **BoltzGen 0.3.2**（`nanobody-anything` 配置）在 1TNF 三聚体上、
以 rim-1 为结合位点约束、VHH 框架固定、CDR 长度区间开放，从头生成序列。
未提供任何已知同靶点阳性 binder 序列，未以任何已知 TNF 抗体为起点。

骨架来源均非 TNF 相关：
- 主骨架为一条非 TNF 的纳米抗体框架（PDB 8QF4 同源框架，已核验不与 TNF 相关）；
- 备用骨架 **5E03**（PDB 5E03 chain A，113 aa）与 **9UOI**（PDB 9UOI chain A，116 aa），
  经 RCSB 检索取得，筛除条件包括标题含 TNF 的条目，以保证不是同靶点已知抗体。

### 1.3 CDR 成熟

对生成的设计做 **ProteinMPNN v_48_020** 迭代：只重新设计 CDR，
框架残基与两个半胱氨酸固定。CDR 边界用 **ANARCI（IMGT 编号）** 定位，
而不是套用模板的线性区间——BoltzGen 允许改变 CDR 长度，线性区间会错位。

### 1.4 筛选

每条候选依次通过四道判据：

| 判据 | 做法 | 本批次结果 |
|---|---|---|
| 合规 | 100–150 aa、仅 20 种标准氨基酸、完整框架与 CDR、恰好 2 个 Cys 且二硫键完整、无 N-糖基化序列、无标签 | 全部通过 |
| 特异性 | 对两个无关蛋白（Arc 67 aa、IL7-Rα 236 aa）各跑一遍同一评分流程，任一 ≥0.10 即淘汰 | 全部 < 0.10 |
| 新颖性 | 本地 MMseqs2 比对已归档的 356 条抗 TNF 抗体链（ANARCI 编号后按 CDR 比较） | 全部本地 clear |
| 界面物理 | 检查预测复合物中重原子间距，< 2.5 Å 记为穿模 | {n_clean}/{len(chosen)} 界面干净 |

另外用 **Boltz-2**（不同模型族）对候选做独立复核，靶标 MSA 相同、
所设计链给单序列比对，作为交叉验证而非筛选门槛。本批次覆盖 {n_boltz}/{len(chosen)} 条。

### 1.5 排序与选片

先过硬判据，再分两层排序：
- **第一层**：界面干净的候选，按代理分从高到低；
- **第二层**：界面存在穿模的候选，按代理分从高到低。

两层的分数都是官方口径的代理分（ESMFold2 + ipSAE10，单体靶标上下文）。
之所以保留第二层：穿模是模型堆积误差，不等于实验必然失败，
且其中部分候选在 Boltz-2 下同样得到较强界面置信度。

多样性约束：全长一致性 >95% 视为同一簇，每簇最多 6 条；
同一母本谱系最多 11 条；至少保留 3 条来自备用骨架的设计，
以防主骨架存在系统性问题的风险。

### 1.6 评分口径（逐项写明，便于复核）

排序用的是官方细则所述流程的本地复现，配置如下：

| 项 | 取值 | 说明 |
|---|---|---|
| 结构预测 | ESMFold2 | 本地权重，非官方权重 |
| 采样 | 1 seed、1 sample、无模板 | 与细则一致 |
| 靶标 MSA | 仅靶标使用 MSA | 与细则一致 |
| 设计链 | 单序列，不使用 MSA | 与细则一致 |
| 评分指标 | **ipSAE**，PAE 阈值 10 Å | 不用 ipTM、pLDDT 等其他量代替 |
| 靶标链数 | **单体**（1 条） | 细则未写明链数，本项目选单体，理由见下 |
| 距离阈值 | 10 Å | 已验证：改用规范的 15 Å 对 353 条候选**零差异**，因界面接触对全部落在 10 Å 内 |
| 方向聚合 | 取两个方向的较大值（ipSAE 表的 `max` 行） | 实测两方向差 0.014（中位 0.010、最大 0.042）；方向约定未获官方确认，故两个方向的值也一并列在 `candidate_mapping.tsv` |

**为什么用单体靶标而不是三聚体**：1TNF 参考结构是三聚体，但本项目的对照实验显示，
在多拷贝靶标上下文下预测复合物几何不成立（最小重原子间距低至 0.46 Å、最多 36 对冲突），
而真实晶体复合物是 2.69 Å、零冲突。用三拷贝算出的分数不可信，
因此排序改用单体上下文，三聚体分数仅作参考保留。

**这不影响提交物**：官方按细则用 ESMFold2 + ipSAE 自行计算评分，本项目的数值只是选片依据，
不作为提交内容。
### 1.7 新颖性与去重自查（按组委会 2026-11-30 答复的口径）

组委会明确了参数并指定了工具，本批次按该口径重新自查：

| 规则 | 官方口径 | 本项目做法与结果 |
|---|---|---|
| 新颖性 | 与已知参考库比对，**CDR 一致性 ≤70%（覆盖 ≥80%）** | ANARCI 提 IMGT CDR，对 356 条已归档抗 TNF 抗体链做直接对齐扫描；本批次最高 CDR 一致性见 mapping 的 `novelty_max_cdr_identity` 列 |
| 去重 | **覆盖总长度 >90% 且一致性 =100%**（抗体仅比 CDR 区），仅保留首次有效提交 | 20 条两两比对：CDR 区完全相同的 0 对，全长完全相同的 0 对 |

**一个必须说明的过程问题**：本项目最初的新颖性筛查用的是前缀对齐的近似比较，
按官方口径重算后发现它**漏检**——有两条候选（`rim-2_03` CDR3 一致性 0.778、
`rim-1_02` CDR2 一致性 0.750）实际**超过 70% 阈值**，旧方法却报为 clear。
改用直接对齐后，这两条已被排除，选片流程也已加入一致性硬门禁。

**工具选择说明**：官方建议 MMseqs2。本项目两条路都跑了，
但发现 MMseqs2 的 k-mer 预筛在 8–12 残基的短 CDR 上会漏掉局部比对
（同一输入 MMseqs2 报 0 命中、直接扫描报 0.67 一致性），
因此以直接对齐为准，MMseqs2 结果作为交叉参考保留。

## 2. 本批次构成

| 项 | 值 |
|---|---|
| 条数 | {len(chosen)} |
| 代理分最高 | {best:.4f} |
| 界面干净 | {n_clean}/{len(chosen)} |
| 落在设计表位上 | {n_epi}/{len(chosen)} |
| 骨架构成 | H11 {scaf['H11']} / 5E03 {scaf['5E03']} / 9UOI {scaf['9UOI']} |
| 带疏水连续段标记 | {n_soft}/{len(chosen)} |

## 3. 必须一并说明的限制

1. **所有数值都是计算预测，不是实测。** 代理分是 ESMFold2 + ipSAE 的本地复现，
   不是组委会的官方评分；两者版本与参数未必一致。
2. **代理分最高者高于本项目跑过的真实纳米抗体正对照（0.8344）。**
   两个模型族都给出一致支持，但仍不能排除两者共享同一盲点。
3. **特异性只测了两个无关蛋白**，广谱交叉反应未知；未测自身免疫原性、聚集、稳定性。
4. **部分候选（{len(chosen) - n_clean}/{len(chosen)}）的预测复合物存在重原子穿模**，
   其代理分应按"可能被模型假象抬高"来理解。
5. **{n_soft} 条带 8–9 个残基的疏水连续段**（位于 CDR3 基部），
   高于本项目自设的 ≤7 发育性启发式。这不是比赛规则，
   但可能提高表达或聚集风险，本地无法评估。
6. **没有 KD、表达量、溶解度、热稳定性或任何实验数据。**
7. 官方提交模板的列名与摘要字数限制未能取得，见 `README.md`。
""", encoding="utf-8")

    (OUT / "FINAL_PREFLIGHT.json").write_text(json.dumps({
        "target": "TNF-alpha (P01375, Val77-Leu233)",
        "molecule_type": "VHH",
        "submission_status": {
            "prepared_locally": True,
            "official_precheck": "not_run",
            "uploaded": False,
            "submitted": False,
            "note": "no organiser interface was contacted; uploading is the team's action",
        },
        "counts": {"sequences": len(chosen), "clean_interface": n_clean,
                   "on_designed_epitope": n_epi, "boltz2_covered": n_boltz,
                   "soft_flagged": n_soft},
        "scaffolds": scaf,
        "score_basis": {
            "metric": "ESMFold2 + ipSAE10, monomer target context",
            "best_in_batch": round(best, 4),
            "is_measurement": False,
            "is_official_score": False,
        },
        "known_gaps": [
            "all numbers are predictions, not assays",
            "the top proxy score exceeds this project's real nanobody positive control (0.8344)",
            "specificity was screened against two unrelated proteins only",
            f"{len(chosen) - n_clean} candidates have predicted interface clashes below 2.5 A",
            f"{n_soft} candidates carry an 8-9 residue hydrophobic run, a disclosed heuristic flag",
            "no KD, expression, solubility or stability data of any kind",
            "the official CSV template columns and summary word limit were never obtained",
            "novelty screening covers this project's archived anti-TNF set, not the organiser's reference library",
        ],
    }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    (OUT / "README.md").write_text(f"""# TNF-α VHH 提交包（{len(chosen)} 条）

状态：**本地准备完成，未上传、未提交。** 官方预检未运行。

## 文件

| 文件 | 用途 |
|---|---|
| `sequences.csv` | 主交付：`index,name,sequence,length` |
| `sequences.fasta` | 同样内容的 FASTA，若上传页要求 FASTA 可直接用 |
| `design_summary.md` | 规则要求的设计方法摘要 |
| `candidate_mapping.tsv` | 每条序列的依据：分数、诱饵、物理、表位、CDR、哈希 |
| `FINAL_PREFLIGHT.json` | 状态、计数、已知缺口 |
| `SHA256SUMS` | 完整性校验 |

## 上传时必须确认的两件事

1. **CSV 列名**。官网真实模板的列名、编码、ID 规则始终没有取得。
   本文件的列名是自描述的（`index,name,sequence,length`），
   若模板要求不同列名或顺序，需按模板重排；序列本身不受影响。
2. **摘要格式与字数**。`design_summary.md` 未按任何未确认的字数限制裁剪。

上传、确认提交是队伍本人的动作；本目录不含任何提交回执。
""", encoding="utf-8")

    # ---- checksums -----------------------------------------------------------
    lines = []
    for f in sorted(OUT.iterdir()):
        if f.name == "SHA256SUMS" or f.is_dir():
            continue
        lines.append(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}")
    (OUT / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"wrote {OUT}")
    for f in sorted(OUT.iterdir()):
        print(f"  {f.name:<28} {f.stat().st_size:>7} B")
    print(f"\nbest {best:.4f}; clean {n_clean}/{len(chosen)}; scaffolds {scaf}; soft {n_soft}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
