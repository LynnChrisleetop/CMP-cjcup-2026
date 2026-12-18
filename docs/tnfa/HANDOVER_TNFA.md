# 长江杯 2026 · TNF-α VHH 赛道 · 完整交接提示词

> 交给接手的执行 agent。**先读完全文再动手。** 本文自包含：路径、命令、实测数字、
> 已证明的结论、踩过的坑、下一步动作。不要凭"看起来合理"重新推导已测过的东西。

---

## 0. 你的角色与不变约束

你接手的是一个**已经跑通并有交付物**的赛道，不是从零开始。

**不变约束（任何情况下不例外）：**

1. **不上传、不提交官方接口。** 只做本地冻结草稿。`FINAL_PREFLIGHT.json` 里
   `official_precheck="not_run"`、`uploaded=false`、`submitted=false` 是硬要求。
2. **结果只写共享盘。** 根目录 `R` 见下。不覆写旧版本。
3. **本地分数一律标注为计算代理（computational proxy）**，不得写成结合证据或名次。
4. **不事后改判据。** 每批开跑前把阈值写进预登记文件，跑完按它判。
5. **区分工具进度四态**：方案提及 / 环境验收 / 完整运行 / 候选晋级。不要混。

**截止时间**：2026-11-30 23:59:59 北京时间（官方）。内部冻结目标 **2026-11-30 18:00**。

---

## 1. 当前状态（2026-11-28 19:35 北京时间实测）

### 1.1 交付物已存在

```
R/submissions/TNFA/20261128_v01/     ← 19 条序列，已冻结，校验通过
```

包含：`sequences.csv`（19 行，name/sequence）、`candidate_mapping.tsv`、
`ROUND_ROSTER.tsv`、`FINAL_PREFLIGHT.json`、`design_summary.md`、`README.md`、`SHA256SUMS`。

**这个版本已满足项目目标。** 后续工作是"能否做得更好"，不是"能不能交"。

### 1.2 分数分布（单体上下文，d0=10）

| # | 设计 ID | ipSAE10 | ipTM |
|---|---|---|---|
| 1 | `rim-1-bulk__rim-1_87` | **0.5222** | 0.784 |
| 2 | `rim-1_run__rim-1_16` | 0.3461 | 0.680 |
| 3 | `rim-1-bulk__rim-1_02` | 0.3135 | 0.699 |
| 4 | `vhh_f2_13_s09` | 0.2153 | 0.632 |
| 5 | `vhh_f2_6_s05` | 0.2032 | 0.614 |
| 6 | `vhh_f2_6_s11` | 0.1913 | 0.626 |
| 7 | `vhh_f2_6_s09` | 0.1799 | 0.602 |
| 8 | `vhh_face3_0_s01` | 0.1630 | 0.552 |
| 9 | `rim-1_run__rim-1_20` | 0.1447 | 0.546 |

已打分去重设计 **322 条**。

### 1.3 正在跑的作业（接手时先确认是否还在）

- **三聚体复评**：`evaluations/TNFA/trimer-top14-20261128`，6/14 完成，单进程跑在 A100。
  日志 `/tmp/trimer-single.log`。每条约 700–790 s。
- **rim-1 第二批生成**：`runs/TNFA/design-20261128/rim-1-bulk2`，**96/96 逆折叠已完成，
  尚未打分**。这是最值得先做的一件事。

---

## 2. 环境与路径

### 2.1 机器

| SSH 别名 | 机器 | GPU | 用途 |
|---|---|---|---|
| `OpenFold3` | di-20260810135306-hjzbh | 1× A100-80G | BoltzGen 生成、RFdiffusion、部分打分 |
| `EnzymeDesign` | di-20260304150614-pbrdq | 2× L4-23G，192 核 | ESMFold2 打分农场 |

**两台机都挂载 `/pyg-vepfs`**，路径互通。

**⚠️ GPU 是共享且不可靠的。** A100 多次被外部租户占用 58–60 GB（`nvidia-smi` 里能看到
进程但 `/proc` 查不到，不是你的进程，**杀不掉**）。表现为：你的 ESMFold2 进程卡在
"loading model" 不产出结果。**遇到就换卡或等，不要反复重启。**

### 2.2 关键路径

```bash
R=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
```

| 内容 | 路径 |
|---|---|
| ESMFold2 venv | `/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python` |
| ESMFold2 权重 | `$R/runs/TL1A/esmfold2-calibration-20261120/weights-xet` |
| **ESMFold2 代码克隆**（必须用这个） | `$R/runs/TL1A/esmfold2-calibration-20261120/biohub-esm` |
| ipSAE（固定版） | `$R/vendor/tnfa-vhh/ipsae/ipsae-pinned.py` |
| BoltzGen 包 | `/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/boltzgen-v6-env/lib/python3.12/site-packages` |
| BoltzGen 用的 python3.12 | `$R/vendor/tnfa-vhh/python/cpython-3.12-linux-x86_64-gnu/bin/python3.12` |
| BoltzGen 权重 | `$R/runs/TL1A/boltzgen-v6-pilot-20261118/checkpoints/*.ckpt` |
| RFdiffusion 源码 | `/pyg-vepfs/public/yw/algorithms/source_repos/RFdiffusion` |
| RFdiffusion 环境 | `/pyg-vepfs/public/yw/algorithms/conda_envs/rfdiffusion/bin/python` |
| RFdiffusion 权重 | `$R/vendor/rfdiffusion-weights/Complex_base_ckpt.pt` |
| ProteinMPNN | `/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN` |
| ProteinMPNN 环境 | `/pyg-vepfs/public/yw/algorithms/conda_envs/proteinmpnn/bin/python` |
| ANARCI（IMGT 编号） | `$R/vendor/tnfa-vhh/anarci-env/bin/ANARCI`（需 HMMER：`/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin` 加进 PATH） |
| mmseqs | `/pyg-vepfs/public/pyg-compute-service/openfold/mmseqs/bin/mmseqs` |
| uniref30 库 | `/pyg-vepfs/public/database/datasets/msaserver_data/uniref30_2302_db` |

### 2.3 远程执行约定

Windows 端用 PowerShell，**引号会被吞**。可靠做法：把 bash 脚本本地写成文件，
`[Convert]::ToBase64String` 编码后 `ssh host "echo <b64> | base64 -d | bash"`。
或 `Get-Content -Raw x.sh -replace "`r","" | ssh host "bash -s"`（注意 CRLF/BOM 会坏事）。

---

## 3. 三条已证明的结论（不要推翻重来）

### 3.1 ✅ ESMFold2 官方口径评分链路可用，且有标尺

| 对照 | 体系 | ipSAE10 | ipTM | 耗时 |
|---|---|---|---|---|
| **正对照** | 真实纳米抗体 H11 × 真实靶标 Arc（8QF4） | **0.8344** | 0.935 | 30 s |
| **阴性对照** | 同一 H11 骨架 × TNF-α（不结合） | **0.0000** | 0.674 | 609 s |

**含义**：尺子有量程、不会凭空造界面。**0.83 ≈ 真实结合物，0.5 ≈ 可考虑，<0.1 ≈ 基本没戏。**

标定详情见 `R/evaluations/TNFA/CALIBRATION-20261128.md`。

### 3.2 ❌ BoltzGen「固定框架 + 设计 CDR」在 TNF-α 上基本无效

投入 180 条设计，最好 0.52（但**仅 1 条**），绝大多数 0.00–0.08。

**根因有硬证据**：BoltzGen 产出的结构与靶标**最小重原子间距 0.16–1.83 Å**、
83–2341 个原子对 < 2.5 Å——物理上不可能的穿模。真实复合物是 2.69 Å、0 个。
BoltzGen 自己的 `final_ranked_designs` 为空，它的过滤器也全否决了。

**结论**：钉死 92 残基刚性框架后，模型只能靠挤压靶标满足表位约束。
**不要再用宽表位（如"跨亚基沟槽"）喂 BoltzGen**。

### 3.3 ✅ 有效的表位形态：**可达界面边缘（rim）**，不是暴露平面、不是埋藏沟槽

- **rim-1** = `[6,7,8,9,11]`（1TNF PDB 编号），平均相对 SASA 0.333，
  定义是「暴露 **且** 与邻亚基有接触」——binder 能咬进去的凹面。
- 命中率：96 条 BoltzGen 设计里 5 条 >0.03，其中 1 条 0.52。
- 对比：暴露平面（face-1/2/3）最好 0.22，埋藏沟槽（groove）全是穿模。

**这是本赛道最有价值的发现。算力要压在 rim 上。**

### 3.4 ⚠️ 三聚体上下文会大幅改变排序

已测 6 条（`evaluations/TNFA/trimer-top14-20261128`）：

| 设计 | 单体 | 三聚体 |
|---|---|---|
| `face-2_04` | 0.0372 | **0.0803**（更高） |
| `rim-1_23` | 0.0304 | **0.0232** |
| `rim-1_02` | 0.3135 | **0.0000**（塌） |
| `rim-1_06` | 0.0542 | **0.0000** |
| `face-3_11` | 0.0138 | **0.0000** |
| `groove-1_00` | 0.0136 | **0.0000** |

**注意**：三聚体档的 ipTM（0.66–0.81）不可用——那是 TNF 三聚体自身界面的贡献，
不代表 binder。只看 ipSAE。

**官方到底用单体还是三聚体未知**，这是预登记里 `min(单体, 三聚体)` 排序键的由来。

---

## 4. 工具清单（全部已实测可用）

在 `$R/tools/tnfa/` 下：

| 工具 | 作用 | 关键用法 |
|---|---|---|
| `score_esmfold2.py` | 官方口径打分主程序 | 见 §5.1 |
| `score_gpu.sh` | 带 GPU flock 的包装（避免同卡双进程 OOM） | `bash score_gpu.sh <gpu> <args>` |
| `check_vhh_compliance.py` | VHH 合规检查（12 项 + 框架分解） | 见 §5.2 |
| `clean_a3m.py` | 清洗 mmseqs 的 a3m（ESMFold2 列口径） | `clean_a3m.py in.a3m out.a3m --max-rows 1024` |
| `build_msa.sh` | 通用 MSA 生成（绝对路径安全） | `build_msa.sh query.fa outdir [threads] [rows]` |
| `make_boltzgen_specs.py` | 从表位 JSON 生成 BoltzGen spec | `--epitopes <json> --out-dir <dir>` |
| `design_batch.sh` | BoltzGen 单表位跑批（已关掉冗余 folding 步） | `<spec> <outdir> <n> <batch> [gpu]` |
| `extract_boltzgen_designs.py` | 从 BoltzGen 输出提序列（优先逆折叠阶段） | `<run_dir> --out x.json` |
| `propose_epitopes_sasa.py` | Shrake-Rupley 真实 SASA 选表位 | 输出 face-*/rim-* |
| `make_rim_variants.py` | 从 rim-1 派生变体 | — |
| `build_rfd_input.py` | 构造 RFdiffusion VHH 输入 PDB | 输出 contig 与重映射表 |
| `run_mpnn_vhh.py` | ProteinMPNN 只设计 CDR | `--backbone-dir X --out-dir Y --num-seq 12` |
| `novelty_screen.py` | 建本地参考库 + 筛查 | 无 `--candidates` 时只建库 |
| `novelty_top.py` | 对 TOP N 出双口径新颖性判定 | `--top 160` |
| `select_finalists.py` | 选片（合规+新颖性+多样性） | 见 §5.3 |
| `freeze_submission.py` | 冻结版本目录 | 见 §5.4 |
| `design_bsa.py` | 设计模型埋藏面积（查穿模用） | — |

**参考资产**：
- `$R/vendor/tnfa-vhh/scaffold/vhh_template.json` — VHH 模板（CDR 边界、Cys 位置、设计串）
- `$R/runs/TNFA/msa-20261128/target_clean.a3m` — TNF MSA（202 条，已清洗）
- `$R/references/novelty_db/TNFA_VHH/local_reference_cdrs.json` — **356 条** TNF 相关抗体链 CDR
- `$R/runs/TNFA/rfdiffusion-20261128/contig.json` — RFdiffusion contig + 残基重映射表

---

## 5. 常用命令（可直接抄）

### 5.1 打分

```bash
R=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
PY=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
export PYTHONPATH=$R/runs/TL1A/esmfold2-calibration-20261120/biohub-esm
export CUDA_VISIBLE_DEVICES=0
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

$PY -u $R/tools/tnfa/score_esmfold2.py \
  --weights $R/runs/TL1A/esmfold2-calibration-20261120/weights-xet \
  --target-fasta $R/targets/TNFA/official_human.fasta \
  --target-msa $R/runs/TNFA/msa-20261128/target_clean.a3m \
  --target-copies 1 \
  --binders <binders.json> \
  --out-dir <eval_dir> \
  --ipsae-script $R/vendor/tnfa-vhh/ipsae/ipsae-pinned.py \
  --seed 42 --loops 20 --steps 200 --shard 0 --num-shards 1
```

- `--target-copies 1` = 单体（约 75 s/条）；`3` = 三聚体（约 600–790 s/条）
- 可续跑：已有 `result.json` 的会自动跳过
- 输出每设计一个 `<name>/result.json`，含 `ipSAE{10,15}`、逐链对分数、ipTM、耗时

### 5.2 合规

```bash
$PY $R/tools/tnfa/check_vhh_compliance.py <fasta> \
  --template $R/vendor/tnfa-vhh/scaffold/vhh_template.json \
  --out <out.json>
```

### 5.3 选片

```bash
$PY $R/tools/tnfa/select_finalists.py \
  --eval-dirs <所有 evaluations/TNFA/* 单体目录，排除 trimer*> \
  --compliance <合并后的 compliance.json> \
  --binders <合并后的 序列.json> \
  --novelty $R/evaluations/TNFA/novelty_final.json \
  --max-total 20 \
  --out $R/runs/TNFA/final/selection.json
```

排序键：`min(单体 ipSAE10, 三聚体 ipSAE10)`（有三聚体时）。
排除：合规不过、新颖性非 `clear_locally`、分数为 0。
限额：每表位 ≤6 条，CDR3 两两一致性 ≤0.85。

### 5.4 冻结

```bash
$PY $R/tools/tnfa/freeze_submission.py \
  --selection $R/runs/TNFA/final/selection.json \
  --out-dir $R/submissions/TNFA/20261129_v02
```
**版本目录必须不存在或为空**（不可变）。冻结后 `cd` 进去 `sha256sum -c SHA256SUMS` 验证。

### 5.5 生成（BoltzGen）

```bash
bash $R/tools/tnfa/design_batch.sh \
  $R/runs/TNFA/design-20261128/specs_sasa/rim-1.yaml \
  $R/runs/TNFA/design-20261128/rim-1-bulk3 96 4 0
```
- 已内置：`--use_kernels false`（必须，否则 Triton 不兼容）、`--steps design inverse_folding`
  （跳过 BoltzGen 自己的 Boltz2 refold，省 3 分钟/条，因为我们用 ESMFold2 选）
- spec 文件名**不能以 `_\d+.yaml` 结尾**（`groove_1.yaml` 会报错，改 `groove-1.yaml`）

### 5.6 生成（RFdiffusion → ProteinMPNN）

```bash
RFD=/pyg-vepfs/public/yw/algorithms/source_repos/RFdiffusion
export PYTHONPATH=$RFD    # 必须！否则 import rfdiffusion 失败
cd $RFD
/pyg-vepfs/public/yw/algorithms/conda_envs/rfdiffusion/bin/python scripts/run_inference.py \
  "inference.ckpt_override_path=$R/vendor/rfdiffusion-weights/Complex_base_ckpt.pt" \
  "inference.output_prefix=$OUT/vhh" \
  "inference.num_designs=24" \
  "inference.input_pdb=$R/runs/TNFA/rfdiffusion-20261128/input_tnfa_vhh.pdb" \
  "contigmap.contigs=[V1-26/7-13/V35-51/7-11/V60-97/8-22/V117-127/0 A1-152]" \
  'ppi.hotspot_res=[A99,A100,A103,A104]' \
  diffuser.T=50

# 然后
$PY $R/tools/tnfa/run_mpnn_vhh.py --backbone-dir $OUT --out-dir ${OUT}_mpnn --num-seq 12
```
- **contig 里的靶标编号是重编号后的 1–152**，不是 PDB 原始 6–157。映射见 `contig.json`。
- 只写 `A1-152`（不写 B/C）= 只对单体设计，快约 3 倍。
- hotspot 参考：face-2 = `[A98,A99,A100,A102,A103,A104,A105]`；rim-1 = `[A1,A2,A3,A4,A6]`

---

## 6. 下一步（按优先级）

### P0 — 给 rim-1-bulk2 打分（最直接提升）
`runs/TNFA/design-20261128/rim-1-bulk2` 已有 **96/96 逆折叠产物但未打分**。
```bash
$PY $R/tools/tnfa/extract_boltzgen_designs.py \
  $R/runs/TNFA/design-20261128/rim-1-bulk2 \
  --out $R/runs/TNFA/rounds/rim1-bulk2/binders.json
# → 合规 → 打分（单体）→ 看是否出现新的 >0.3
```

### P1 — 补齐三聚体复评
`evaluations/TNFA/trimer-top14-20261128` 还差 8 条（`rim-1_87` 冠军尚未测）。
按 §5.1 用 `--target-copies 3` 重跑该目录即可（会跳过已完成的）。
**冠军的 min() 值决定 v02 的排序。**

### P2 — 继续放量 rim-1
已证明 rim 有效。每 96 条约出 5 条 >0.03。GPU 允许就继续：
```bash
bash $R/tools/tnfa/design_batch.sh .../specs_sasa/rim-1.yaml .../rim-1-bulk3 96 4 0
```
也可试 `specs_rim/rim-1b.yaml`（略微加宽的变体）。

### P3 — 出 v02
当 P0/P1 有新证据时：重跑新颖性（`novelty_top.py --top 200`）→ 选片 → 冻结
`submissions/TNFA/20261129_v02`。**名单无变化就不出新版**，只在 `evaluations/` 记证据增量。

### P4（可选）— 补第二模型交叉验证
用 OpenFold3 服务（`http://127.0.0.1:8000`，`/api/v1/jobs`）或 AF2 复算终选，
只作**否决**用（两模型都说没界面才淘汰），不作排序主依据。

---

## 7. 死路清单（别重走）

| 别做 | 原因 |
|---|---|
| 用 BoltzGen + 固定框架 + 宽/埋藏表位 | 全部穿模，最小间距 0.16–1.83 Å，分数 0 |
| 用 `groove-1` / `groove-2` 表位 | 埋在亚基之间，binder 进不去 |
| 相信三聚体档的 ipTM | 那是 TNF 三聚体自身界面贡献，与 binder 无关 |
| 把 Molecule 用 40–100 aa 的 `check_sequence_compliance.py` 检查 VHH | 窗口硬编码，VHH 必须用 `check_vhh_compliance.py` |
| 同卡跑两个 ESMFold2 | OOM。用 `score_gpu.sh`（flock 串行） |
| 用 `pgrep -c ... \|\| echo 0` 做等待循环 | 返回值两行，`[ -eq ]` 报错。用 `${N:-0}` |
| 直接 `python -m boltzgen...` 用旧 venv | 它的 python 是断链。用外部 3.12 + `PYTHONPATH=<site-packages>` |
| 想用装好的 `esm` 包 import `EsmFold2Model` | 不行，必须 `PYTHONPATH=$R/.../biohub-esm` |
| 相信 A100 一直可用 | 多次被外部租户占 58–60 GB，不是你的进程，杀不掉 |
| 为凑 20 条而放宽新颖性/合规 | 违规风险 > 数量收益 |

---

## 8. 交付标准

`submissions/TNFA/<version>/` 必须齐套且自洽：

- `sequences.csv`：`name,sequence` 两列，≤20 行，全部 100–150 aa、仅 20 种标准氨基酸
- `candidate_mapping.tsv`：提交名 → 设计 ID → 序列哈希 → 双上下文分数 → CDR → 表位
- `ROUND_ROSTER.tsv`：每条角色，官方预检/上传/提交三列必须为 `not_run`/`false`/`false`
- `FINAL_PREFLIGHT.json`：内部结论 + **known_gaps 必须如实列出未做的事**
- `design_summary.md`：方法摘要，**必须写明分数是计算代理、对照标尺是多少**
- `SHA256SUMS`：`sha256sum -c` 必须全 OK

**汇报口径**：报实数。不报"正在努力"，报"N/20、最好分 X、卡在哪"。

---

## 9. 一句话总结现状

> 工具链全通、标尺已标定、交付物 v01 已在盘上（19 条，最好 0.5222）。
> 剩下的工作是把 rim-1 第二批以及后续放量的结果打出来，
> 补完三聚体复评，用 `min(单体, 三聚体)` 重新排序，必要时出 v02。
> **绝对水平仍显著低于真实结合物（0.83），入围希望不大——这一点必须如实汇报，不许包装。**
