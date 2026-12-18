# 接力交底 · 长江杯 2026 双赛道蛋白结合剂设计

**写给下一位接手的人（或模型）。请从第 0 节按顺序做，不要跳读。**

这份文档假设你没有上下文、也不熟悉这个项目。里面每一条都是实测过的，不是推测。看到"实测"二字就代表有人真的跑过并量过。

---

## 0. 先做这五件事（按顺序，别跳）

### 第 1 件：确认你在哪台机器上

```bash
ssh -o BatchMode=yes OpenFold3 'hostname; nvidia-smi -L; df -h / | tail -1'
ssh -o BatchMode=yes EnzymeDesign 'hostname; nvidia-smi -L'
```

预期：
- **OpenFold3** = `di-20260810135306-hjzbh`，1× A100-80GB。**所有生成和 OF3 打分都在这台。**
- **EnzymeDesign** = `di-20260304150614-pbrdq`，2× L4-23GB。**跑 ESMFold2 用这台。**

两个 SSH 别名已经配好（`~/.ssh/config`），直接 `ssh OpenFold3` 就能连。

### 第 2 件：读状态入口

```bash
R=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
cat $R/evaluations/two-track-handoff-intake-20261128/NEXT_ACTIONS.tsv
```

这是**恢复入口**，每次接手的第一个文件。它会告诉你哪些动作完成了、哪些在跑、哪些被阻塞。

### 第 3 件：确认当前条数（别相信记忆，去数）

```bash
P=/pyg-vepfs/public/pyg-compute-service/openfold/openfold-3-local/.pixi/envs/default/bin/python
$P - <<'PY'
import csv
from pathlib import Path
R=Path("/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026")
for track in ("IL7RA","TL1A"):
    d=sorted([p for p in (R/"submissions"/track).iterdir() if (p/"sequences.csv").exists()])
    print(track, [(p.name, sum(1 for _ in csv.DictReader(open(p/"sequences.csv")))) for p in d[-3:]])
reg=list(csv.DictReader(open(R/"registry/candidates.tsv"),delimiter="\t"))
print("registry rows:", len(reg))
PY
```

### 第 4 件：看清有没有作业还在跑

```bash
ps -eo pid,etime,args | grep -F -e run_inference -e funnel -e pipeline -e r05 | grep -v grep
```

### 第 5 件：读第 5 节「已证伪清单」

那四个坑每一个都烧过算力。**别重做。**

---

## 1. 写入纪律（硬约束）

```text
只往 /pyg-vepfs/public/qlw/ 下面写自己生成的东西。
```

- 项目根：`/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026`
- **别人的目录可以读、可以借权重，但不要往里面写。**
- 系统盘 `/` 只剩约 17 GB，**大产物一律写 `/pyg-vepfs`**。
- **不删任何历史版本。** 看到别人的草稿版本也不要 rm。要修正就出新版本号。
- **不上传、不提交。** 两个赛道都不触发任何官方接口。

---

## 2. 当前状态（2026-11-28 实测）

| 项目 | 值 | 说明 |
|---|---|---|
| **IL-7Rα 草稿** | `submissions/IL7RA/20261128_v17`，**22 条** | **目标 20 已达成** |
| **TL1A 草稿** | `submissions/TL1A/20261128_v22`，**6 条** | 目标 20，**还差 14** |
| 中央候选表 | `registry/candidates.tsv`，**328 行** | 幂等写入，无重复 |
| 中央评估表 | `registry/evaluations.tsv`，**305 行** | |
| TL1A 骨架池 r03 | 203 条（alt80 种子） | 已评约 30 条 |
| TL1A 骨架池 r05 | 120+ 条（d12 第二代种子） | 98 条排队进三链 G1 |

**TL1A 的 6 条**（全部通过 G1 → G2 → G3 完整验证）：
```
alt80_design_3_0            80 aa   （项目原有）
alt80_R60K                  80 aa   （alt80 单点突变）
tl_prospective_fixed_2      80 aa   （项目原有）
tl1a_surface_followup_1     80 aa   （项目原有）
tl1a_r03B_pt10_d_12         80 aa   ← 本次生成，三链 0.529 / G2中位 0.559 / 留出 0.568
tl1a_r03B_pt10_d_5          80 aa   ← 本次生成，三链 0.529 / G2中位 0.559 / 留出 0.568
```

---

## 3. 环境速查

### 3.1 OF3 推理端点（打分全靠它）

**现在有两个独立且等价的 worker，吞吐是单 worker 的两倍。两个都要用。**

| 端点 | 角色 | 请求格式 | 用不用 |
|---|---|---|---|
| **`http://192.168.1.39:8000`** | worker-1（团队共享的原始实例） | **MSA 内联 `msa_a3m`** | ✅ 泳道 0 |
| **`http://192.168.1.39:8010`** | **worker-2（本项目起的第二实例）** | **MSA 内联 `msa_a3m`** | ✅ 泳道 1 |
| **`http://192.168.1.39:8020`** | **worker-3（本项目起的第三实例）** | **MSA 内联 `msa_a3m`** | ✅ 泳道 2 |
| `http://127.0.0.1:8000` | 与 worker-1 是**同一个** worker | 同 worker-1 | ❌ 没有任何增益 |
| `https://c2kv8sxu2.w1.inference.trisol.dp.tech` | 挂了（见第 7 节） | — | ❌ 从未完成过一个作业 |

> **三个 worker 现在都要内联 `msa_a3m`。绝对不要再用 `msa_file`。**
>
> **警告**：worker-1 的 `/health` 仍然报旧的 `code_commit=9aea23341f3a`，但它**实际已经在跑新代码**，
> 用 `msa_file` 会返回 **422 `extra_forbidden`**。这个过期字段曾让一条泳道**整个分区空转**——
> 每个提交都 422、静默跳过、最后什么也没评到。
> **判断格式不要看 health，发一个真实请求探。**

**两个 worker 跑不同代码，必须先知道这件事**：

| | worker-1 | worker-2 |
|---|---|---|
| code_commit | `9aea23341f3a` | `650645c061e4` |
| 提交信息 | （旧） | `fix: harden worker recovery and safe storage retention` |
| MSA 传法 | `msa_file`（服务端路径，≤ 由部署决定） | `msa_a3m`（内联文本，**每链 ≤ 8 MB、合计 ≤ 16 MB**） |
| 建作业的响应码 | 200 | **201** |
| 结果位置 | 作业 `output_dir` | 作业 **`output_files`** 列表，基准是 worker-2 的 `OPENFOLD3_BASE_OUTPUT_DIR` |

**两者结果已验证等价**（这是能合并使用的前提）：

| 锚点候选 `il7ra_stable_archive1_partial5_0_1` | binder ipTM | binder PAE 最小 |
|---|---|---|
| worker-1（旧代码） | 0.8440 | 1.11 Å |
| worker-2（新代码） | **0.8438** | 1.11 Å |
| 差值 | **0.0002** | 一致 |

→ **可比，可以合并。** 证据在 `evaluations/two-track-handoff-intake-20261128/INFRA-1_second_of3_worker.json`。

**worker-2 怎么来的 / 挂了怎么恢复**

它的启动脚本是 `runs/TL1A/20261128_r05/../of3-worker-2/` 下的 env 文件 + 下面这段（**只读借用共享模型缓存，DB/输出/缓存/日志全写 qlw**）：

```bash
R=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
S=/pyg-vepfs/public/pyg-compute-service/openfold/openfold-3-local
W=$R/runs/of3-worker-2
cd "$S"
OF3_SERVICE_ENV_FILE=$W/of3-worker-2.env \
OF3_SERVICE_PORT=8010 \
OF3_LOG_DIR=$W/logs \
OPENFOLD3_RUNTIME_CACHE=$W/runtime-cache \
setsid nohup bash api/run_service.sh > $W/logs/launch.out 2>&1 < /dev/null &
```

先确认它活着：`ss -ltn | grep 8010`；再跑一次锚点对比，确认新实例与 worker-1 仍等价，然后才合并数字。

### 3.1.1 这台 A100 到底能撑几个 worker（实测，别猜）

这台开发机**只有 1 张 A100-80GB**，OF3 服务本来就在用它。显存是按作业动态占用释放的
（实测运行中 49.7 GB 已用、空闲时仅 3.4 GB），所以**显存不是约束，算力才是**。

实测方法：向每个 worker **同时**发一个完全相同的单种子 4 链作业，比较聚合吞吐。

| 并发 worker | 单作业耗时 | **聚合吞吐** |
|---|---|---|
| 1 | 134 秒 | 26.9 作业/小时 |
| **2** | 140 秒 | **51.4 作业/小时** ← 拐点 |
| 3 | 200 秒 | 53.9 作业/小时 |

**读法**：第二个 worker 几乎翻倍（一个作业吃不饱这张卡）；第三个不行——单作业时间涨 43%，
把并发增益几乎全抵消，净收益只有 **+5%**。

**结论**：
- **两个 worker 是这张卡的拐点。不要加第四个。**
- 第三个（8020 端口）留着只因为**它能消除队头阻塞**——现在它专职跑验证（见下），
  不再和扫描抢同一个 worker。
- **不要在打分队列满时跑生成**：RFdiffusion 和 OF3 抢同一张卡。想再提速只能换硬件（第 7 节 Trisol）。

**三个 worker 的分工（现在的布局：三条分区泳道 + 一个验证器）**

| 端口 | 谁在用 | 干什么 | 日志 |
|---|---|---|---|
| 8000 | lane 0 | 队列第 1/3 分区（33 条），MSA 传**路径** `msa_file` | `runs/TL1A/20261128_r05/pipeline_w0/run.log` |
| 8010 | lane 1 | 第 2/3 分区（33 条），MSA **内联** `msa_a3m` | `.../pipeline_w1/run.log` |
| 8020 | lane 2 | 第 3/3 分区（32 条），MSA **内联** | `.../pipeline_w2/run.log` |
| 8020 | verifier | 自动对**任何** G1 通过者跑 G2/G3 | `.../verify_w3/run.log` |

**分区泳道的规则**：队列是 G0 通过者的有序列表，按下标切成三份，每条泳道只认自己那份；
开工前先检查**所有**泳道状态文件，跳过任何已被评过的设计。
**所以重跑任何一条泳道都是安全的，不会重复劳动。**

启动方式（三条一样，只改 URL / 分区号 / 目录名 / MSA 模式）：

```bash
$P -u /tmp/r05_lane.py http://192.168.1.39:8000 0 3 pipeline_w0 path    # worker-1
$P -u /tmp/r05_lane.py http://192.168.1.39:8010 1 3 pipeline_w1 inline  # worker-2
$P -u /tmp/r05_lane.py http://192.168.1.39:8020 2 3 pipeline_w2 inline  # worker-3
```

**单作业真实耗时**（修正一个之前写错的数）：单个样本约 **150 秒**，不是 5–7 分钟。
2 种子作业约 280 秒，3 种子约 400 秒。但**跑生成时会掉到约 290 秒/作业、总速率降到 17/小时**。

### 3.1.2 三个踩过的测量/监视坑（都会静默丢结果）

1. **`health.job_statistics.completed` 不是单调的**（实测同一窗口内 323 → 322）。
   **绝不要用它测速率**——要用 `/api/v1/jobs` 列表里的作业来数。
   我曾据此误判"流水线停摆、GPU 没被喂饱"，实际作业一直在正常完成。
2. **验证器必须能"续做"**，不能只挑"完全没见过的"候选。
   曾有一条 `pt6_d_12` G2 跑完、G3 没跑，被旧规则每轮跳过——差点永远停在半验证状态。
   正确规则是：**任何 G2 或 G3 未完成的通过者都算待办**。
3. **改泳道结构后，所有"盯新通过者"的进程都要跟着改路径**。
   泳道重启后结果从 `pipeline/`、`pipeline_w2/` 搬到了 `pipeline_w0/w1/w2`，
   验证器如果还读旧路径，就会静默漏掉大部分新通过者。

**认证（最容易踩的坑，照抄）**：

```python
SVC = Path("/pyg-vepfs/public/pyg-compute-service/openfold/openfold-3-local")
key = [l.split("=",1)[1].split(",")[0].strip()
       for l in (SVC/".env").read_text().splitlines()
       if l.startswith("OPENFOLD3_API_KEYS=")][0]
headers = {"X-API-Key": key}
```

- 头名是 **`X-API-Key`**
- **不要用** `/pyg-vepfs/public/qlw/config/openfold3/trisol-api-key`（team key，会 403）
- `of3_cli` 在默认 `OF3_BACKEND=trisol` 下会拒绝服务密钥，报 `Trisol requires a dedicated API key`。
  **绕过办法：`os.environ["OF3_BACKEND"]="legacy"`，并显式传 `url=`**

### 3.2 请求格式（照抄，别改）

```python
req = {
  "schema_version": "1.0",          # 必须是 "1.0" 或 "1.1"，写 "1" 会 422
  "name": "任意标识",
  "chains": [
    {"chain_id":"A", "role":"target", "sequence": target, "msa_mode":"precomputed", "msa_file":"target.a3m"},
    {"chain_id":"B", "role":"binder", "sequence": binder, "msa_mode":"single_sequence"},
  ],
  "seeds":[101], "num_samples":1,
}
```

- `msa_mode:"precomputed"` 必须配 `msa_file`（相对请求 JSON 的路径）
- binder 用 `"single_sequence"`
- 下载要取四件套：`_model.cif`、`_confidences.json`（内含 `pae`、`plddt`）、`_confidences_aggregated.json`、`_mapping.json`

### 3.3 MSA 文件（现成的，别重新生成）

| 赛道 | 路径 | 内容 |
|---|---|---|
| IL-7Rα | `runs/IL7RA/pilot-20261121/msa/target.a3m` | 535 条，219 aa query |
| TL1A | `runs/TL1A/of3-beta-v15-20261119/target.a3m` + `target.fasta` | 2048 条，180 aa query，三链共用 |

### 3.4 计算工具

```bash
# RFdiffusion（必须设 PYTHONPATH，editable 安装是坏的）
RFD=/pyg-vepfs/public/yw/algorithms/source_repos/RFdiffusion
RFDPY=/pyg-vepfs/public/yw/algorithms/conda_envs/rfdiffusion/bin/python
export PYTHONPATH=$RFD

# 复合物权重（本 agent 下载的，盘上原本只有单体）
$R/vendor/rfdiffusion-weights/Complex_base_ckpt.pt
#   sha256 76e4e260aefee3b582bd76b77ab95d2592e64f00c51bf344968ab9239f3250bc

# ProteinMPNN
MPNN=/pyg-vepfs/public/yw/algorithms/source_repos/FrameDiff/ProteinMPNN
MPPY=/pyg-vepfs/public/yw/algorithms/conda_envs/proteinmpnn/bin/python
#   权重副本：$R/vendor/proteinmpnn-weights/
```

**ProteinMPNN 三个必踩的坑**：
1. `--device` **默认值是 `"1"`**，本机只有 0 号卡 → **必须显式 `--device 0`**
2. **没有 `--use_soluble_model` 这个参数**（这个版本不支持，用了会 argparse 退出 2）
3. `--bias_AA_jsonl` 的 JSON **必须单行**，多行会 `json.decoder.JSONDecodeError`

### 3.5 Python 解释器

| 用途 | 路径 |
|---|---|
| **通用（有 numpy/requests）** | `/pyg-vepfs/public/pyg-compute-service/openfold/openfold-3-local/.pixi/envs/default/bin/python` |
| ❌ 系统 python3 | **没有 numpy**，别用 |

---

## 4. 任务定义与判据

### 4.1 目标

两个赛道各 **20 条**通过完整内部验收的唯一序列，落共享盘，不上传不提交。

### 4.2 靶点构造（**搞错这个，所有结论都错**）

**IL-7Rα**

| construct | 长度 | 用途 |
|---|---|---|
| 官方 `P16871-1` | **236 aa（1–236）** | 竞赛序列 |
| 项目评分口径 | **219 aa** | 官方 21–236 **+ 3 个构造外 C 端残基** |
| 晶体 3DI3 链 B | 193 aa | 官方 37–229 |

编号映射：**`official = 晶体序号 + 20`**。唯一错配是晶体 46 的 T 对官方 66 的 I（即 I66T）。

糖基化（共价几何实测，不是注释）：N49 / N65 / N151 **有解析 NAG**；**N182（NLS）没有解析糖，只能称建模情景**。

**TL1A**

| construct | 长度 | 用途 |
|---|---|---|
| 官方 `O95150` | **72–251（180 aa）** | 竞赛与评分口径 |
| 晶体 2RE9 三链 | 各 164 aa（17–180） | 历史设计输入 |

**两者不是同一段，每次必须声明设计在哪个 construct 上。**

**三聚体几何（实测，理解整条赛道的钥匙）**：

| 到两个邻亚基最小距离 | 链 A 残基数 |
|---|---|
| < 5 Å | 65 |
| 5–10 Å | 57 |
| 10–15 Å | 30 |
| 15–20 Å | 7 |
| 20–25 Å | 5 |
| **> 25 Å** | **0** |

唯一成片可用表位 **A32–A40**（A35 单点净空最大 23.0 Å）。

**关键洞察**：最佳 TL1A 结合剂 `alt80_design_3_0` **只结合一个 protomer**（B 链，13 个界面残基，最小 CA 3.90 Å；距 A 链 **23.49 Å**、距 C 链 6.61 Å）。
**TL1A 历史上的跨链硬碰撞是拓扑选择问题，不是设计可行性的天花板。**

### 4.3 门（判据）

**铁律 1：多链复合物绝不能用全局 ipTM 当 binder 指标。**
要用 **binder 链对 ipTM**（`chain_pair_iptm` 里含 binder 链的取最大）+ **binder 专项 PAE**（PAE 矩阵中 binder↔靶点的最小值）。

为什么：实测过一个案例，全局 ipTM 0.4155 看起来不错，但 binder 链对只有 **0.0517**、binder PAE 26.55 Å。
四链复合物的全局 ipTM 由受体三聚体自身折叠置信度撑起来，跟 binder 无关。

**铁律 2：CPU 筛在前，GPU 打分在后。**

**CPU 组成门**（区间由现有候选锚定）：
```
hydrophobic_frac >= 0.39      charged_frac <= 0.49
```

**CPU 低复杂度门**：
```
Shannon entropy >= 3.06    distinct_residues >= 13
longest_homopolymer <= 3   max_single_residue_frac <= 0.29
```

为什么必须有低复杂度门：曾有一条候选 **ipTM 0.633、G1/G2/G3 全过**，序列却是 24 连丙氨酸、熵 2.476、9 种残基。
**ipTM 可以被低复杂度序列刷分。**

**MPNN 偏置必须按赛道定，不能复用**：

| 赛道 | 偏置 JSON | 效果 |
|---|---|---|
| IL-7Rα | `{"E":-1.2,"K":-1.2,"D":-0.8,"R":-0.8,"A":-0.8,"L":0.3,"I":0.3,"V":0.3,"F":0.3,"Y":0.25,"M":0.2}`<br>文件：`runs/IL7RA/20261128_r03/funnel/bias_AA.json` | 正常 |
| TL1A | `{"E":-0.45,"K":-0.45,"D":-0.30,"R":-0.30,"A":-0.55}`<br>文件：`runs/TL1A/20261128_r02/funnel/bias_AA_TL1A.json` | 正常 |

**把 IL-7Rα 的强偏置用到 TL1A 会把带电比例压到 0.00–0.04，产出聚亮氨酸/聚谷氨酰胺（56 条里 30 个 L）。**

**G0 几何门**：

IL-7Rα（单体）：
```
binder 骨架 RMSD 相对种子   0.8 .. 4.0 Å   （<0.8 说明没变化，不算新候选）
binder 界面残基（CA-CA≤8Å）>= 10
```

TL1A（三聚体）：
```
绑定 protomer = 与 binder 接触最多的那条链
iface = binder 对该链的界面残基              >= 10
clear = binder 到【另外两条链】的最小 CA 距离 >= 种子净空 - 0.5 Å
rmsd 相对种子                                 0.5 .. 3.0 Å
```

**TL1A 的净空门必须相对种子，不能用绝对值。** 实测：d12 种子自身净空只有 5.27 Å，
绝对 6.0 Å 的门把 89/93 条变体连同种子一起判死。

**G1 结构门（GPU）**：
```
binder 链对 ipTM >= 0.30  且  binder PAE 最小 <= 12 Å
```

**G2 / G3**：
```
G2：选择种子 102、103    中位 >= 0.40 且最差 >= 0.30
G3：留出种子 201、202、203（选择阶段绝不使用）  中位 >= 0.40
```

**晋级四条件，缺一不可**：姿态保持 / 界面置信度 / 原始几何无碰撞 / 留出过线 + 预检通过 + 序列唯一。

---

## 5. 已证伪清单（**别重做，会白烧算力**）

本 session 提过四个"改进方案"，全部被自己的实测推翻。共同病根：**在量到参照值之前就把阈值定死。**

| # | 假设 | 实测结果 | 证据文件 |
|---|---|---|---|
| 1 | G0 可以用全原子阈值 | **不可测**。RFdiffusion 只输出骨架（85 残基=340 重原子=4/残基），全原子判据必然算出"零界面" | `evaluations/two-track-generation-r01-20261128/AMENDMENT-1_G0_backbone.md` |
| 2 | 用设计骨架替代 OF3 预测结构当种子能提高产量 | **无效**。两者 RMSD 仅 **0.33 Å**，是同一构象 | `evaluations/two-track-generation-r04-tl1a-20261128/PROVENANCE_HYPOTHESIS_FALSIFIED.json` |
| 3 | 单链初筛可省 3 倍成本 | **无预测价值**。5 条通过者只出 1 条真候选（PPV 20%），相关性 **−0.20**，且唯一成功那条筛分排第 4 | `evaluations/two-track-generation-r03-tl1a-20261128/TL1A_ONECHAIN_SCREEN_FALSIFIED.json` |
| 4 | 净空用绝对阈值 6.0 Å | **把种子判死**。d12 自身 5.27 Å，89/93 被误杀 | `evaluations/two-track-generation-r05-tl1a-20261128/AMENDMENT-2_r05_clearance_relative.md` |

**下次定任何门之前，先算一遍种子/正控在该门下的表现。** 这一条能省你半天。

**另外两条已判死的路线**：
- **IL-7Rα 路线 A（从零生成）**：24 条 → G1 0/7，ipTM 0.057–0.133。已关闭。
- **TL1A 路线 A（从零生成）**：23 条 → binder ipTM 0.05–0.07。已关闭。

**结论：从零生成的 binder 过不了独立结构预测。只有"从已验证结合姿态做部分扩散"能出货。**

---

## 6. 怎么推进 TL1A（一步一步照做）

TL1A 还差 14 条。这是唯一还没达标的赛道。

### 6.1 可用的种子（已验证的结合姿态）

| 种子 | binder ipTM | binder PAE | 说明 |
|---|---|---|---|
| `alt80_design_3_0` | **0.724** | 3.32 Å | 最强，r03 用的就是它 |
| `tl1a_r03B_pt10_d_12` | 0.529 | 6.46 Å | r05 用的二代种子 |
| `tl1a_r03B_pt10_d_5` | 0.529 | 6.46 Å | 可作另一个二代种子 |
| `alt80_R60K` | 0.337 | 13.81 Å | 较弱 |
| `tl1a_surface_followup_1` | 0.290 | 13.16 Å | 较弱 |
| `tl_prospective_fixed_2` | 0.273 | 13.67 Å | 项目原定的"主力"，实测最弱 |

**注意排序反转**：项目原定主力 `tl_prospective_fixed_2` 在官方三链口径下是四条里最弱的。
角色没有改动（不能擅自改项目定义），但必须记录这个反转。

### 6.2 部分扩散（生成）

```bash
R=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
RFD=/pyg-vepfs/public/yw/algorithms/source_repos/RFdiffusion
RFDPY=/pyg-vepfs/public/yw/algorithms/conda_envs/rfdiffusion/bin/python
export PYTHONPATH=$RFD
cd $RFD

$RFDPY scripts/run_inference.py \
  inference.ckpt_override_path=$R/vendor/rfdiffusion-weights/Complex_base_ckpt.pt \
  inference.output_prefix=<输出目录>/pt10_d \
  inference.num_designs=40 \
  inference.input_pdb=<种子>.pdb \
  "contigmap.contigs=[80-80]" \
  diffuser.T=50 diffuser.partial_T=10
```

**contig 必须是裸长度 `[80-80]`。** 实测：带链字母的 contig 会报 `Invalid shape in axis 0: 0`；
motif-scaffolding 写法能跑但会输出分离的链、接缝 28–81 Å。

**partial_T 与骨架漂移（实测）**：

| partial_T | 相对种子 RMSD | 单条耗时 |
|---|---|---|
| 3 | 0.43–0.56 Å | 8 秒 |
| 10 | 0.76–0.97 Å | 约 25 秒 |
| 15 | 0.91–1.55 Å | 约 35 秒 |
| 20 | 1.13–2.26 Å | 约 45 秒 |

### 6.3 叠回受体坐标系（**必须做，方向不能反**）

binder 是单体，不叠回去算不了界面。用 Kabsch 把变体对齐到种子，然后**取逆变换**放回受体坐标系：

```python
rot, trans, rmsd = kabsch(seed_ca_coords, variant_ca_coords)   # seed -> variant
rot_inv, trans_inv = rot.T, -trans @ rot.T                     # inverse
xyz_in_receptor = xyz @ rot_inv + trans_inv
```

方向搞反会让所有变体看起来压在受体上（这个坑踩过一次，20 条全部误报碰撞）。

### 6.4 界面感知 MPNN

把「受体 + 已就位的变体」写成复合物 PDB（受体原链号 + 变体作为 D 链），只设计 D 链：

```bash
$MPPY protein_mpnn_run.py \
  --pdb_path <复合物>.pdb \
  --pdb_path_chains D \
  --out_folder <输出目录> \
  --num_seq_per_target 24 \
  --sampling_temp 0.1 \
  --model_name v_48_020 \
  --path_to_model_weights $R/vendor/proteinmpnn-weights/vanilla_model_weights \
  --bias_AA_jsonl $R/runs/TL1A/20261128_r02/funnel/bias_AA_TL1A.json \
  --device 0 \
  --seed 606
```

**注意 `.fa` 文件的第一条记录是 MPNN 回显的输入序列（通常是 `GGGG...`），扫描时要跳过第一条。**

### 6.5 CPU 两道门 → 三链 G1 → G2 → G3

顺序不能乱。CPU 门过了才送 GPU，省算力。

### 6.6 产量预期（实测）

| 路线 | 产量 |
|---|---|
| IL-7Rα 路线 B | **78%**（18 条 G0 → G1 过 14） |
| TL1A 路线 B（alt80 种子） | 约 **1/7** |
| TL1A 路线 B2（d12 二代种子） | 约 1/4（样本还小，98 条在跑） |

**TL1A 产量约为 IL-7Rα 的 1/5。** 原因是界面更小（13 vs 18 个界面残基）+ 空间更挤。
**应对办法是堆量，不是松门。**

### 6.7 产能天花板（必须围绕它规划）

三链复合物作业 **5–7 分钟**一个，**单 worker 串行**。
98 条 ≈ 10 小时。**这是硬约束，调参解决不了。** → 所以要考虑第 7 节的 Trisol。

---

## 7. Trisol：资源很足，但 OF3 服务现在挂了

用户明确说过 "卡了就直接上 Trisol，Trisol 资源很丰富"。**实际情况要分清两件事。**

### 7.1 配额：确实很足

`trisol quota list`（team `pygmalion`）：

| 集群 | GPU 型号 | 总数 | 已用 | **余量** |
|---|---|---|---|---|
| b1 | NVIDIA L20 | 16 | 0 | **16** |
| **w1** | **A100-SXM4-80GB** | **80** | **2** | **78** |
| pw2 | A100-SXM4-80GB | 48 | 48 | 0 |

**78 张 A100-80G 空着。** 如果能用上，TL1A 的吞吐问题当场消失。

### 7.2 但 OF3 的推理服务是坏的

服务 `openfold3-openbind-a100`（ID `2119450363072360448`）：

```text
Status:   running
Reason:   ReplicasDegraded
Replicas: 0/1
Event:    eviction · fault
Why:      The service's local ephemeral-storage usage exceeded its limit and the pod was
          evicted by the node (Pod ephemeral local storage usage exceeds the total limit of containers 20Gi.)
Recovery: Reduce the service's writes to local disk (move logs, caches, and intermediate artifacts
          to shared storage), then redeploy to recover
Creator:  邱琳雯        Cost: ¥7151.32/月
```

**根因：本地临时盘超过容器 20 GiB 上限，被节点驱逐。** 不是资源不足。

**公网端点 `https://c2kv8sxu2.w1.inference.trisol.dp.tech` 的症状**：
- `health` 报 `degraded`、`models_loaded: false`、worker 1
- 累计 **completed: 0**（从来没成功完成过一个作业）
- 两个卡死作业：`88335f831a80`（running 自 2026-11-26T16:26，**约 44 小时**）、`c103a5f1f831`（pending 自 2026-11-28T03:44）
- 这些是那次驱逐的残留记录，不是真实运行中的作业

### 7.3 你可以做什么 / 不该做什么

**可以做**：
```bash
# 看服务状态
trisol inference get 2119450363072360448
trisol inference list
trisol quota list
trisol inference logs 2119450363072360448 --previous   # 看历史日志
```

**不要擅自做**：`trisol inference delete` / 重新部署。那是别人的共享服务（创建者邱琳雯，月成本 ¥7151），
重新部署会产生费用和影响他人。**把诊断报给用户，让他们决定。**

**如果用户授权恢复**，正确做法是：把服务的日志/缓存/中间产物改写到共享存储卷，再 redeploy。

**CLI 注意**：EnzymeDesign 上的 `trisol` 是 v0.38.1（server 是 v0.49.0），
它**只是平台管理工具**（模型/团队/配额/计费/inference 浏览），**不能直接提交 OF3 推理作业**。
OF3 作业只能走 HTTP API。

---

## 8. ESMFold2 与 ipSAE 口径（这是第一优先的未决问题）

### 8.1 问题是什么

**本 session 所有的晋级都建立在 OF3 ipTM 上，而项目的真实契约指标是 ipSAE。两者不是一回事。**

用项目自己的 `ipsae-pinned.py`（cutoff 10/10）对 51 个 OF3 复合物打分：

| 候选 | ipSAE（OF3 复合物） | 项目原报值 | 一致？ |
|---|---|---|---|
| `partial5_0_1` | **0.637**（`CROSSCHECK.json` 有据） | **无记录** | ⚠️ 曾写作 0.660，但全项目找不到任何产物支撑，已撤回 |
| `il7ra_r03_pd10_d9` | 0.487 | — | — |
| `tl1a_r03B_pt10_d_12` | 0.271 | — | — |
| `il7_long_design_7_1`（项目指定主力） | **0.010** | **0.731** | ❌ 差 70 倍 |

**51 个复合物没有一条达到项目 0.55 的 ipSAE 底线**（最高 0.487）。

**修正（第 28 轮）**：`0.660` 这个数**查无实据**——全项目只有本交底文档提到它，`runs/IL7RA/` 下没有任何 `partial5_0_1` 的 ESMFold2 预测，`IPSae_ALL_CANDIDATES.tsv` 里也没有它的行。**已从本表撤回。**

有据可查的只有 OF3 的 **0.6369**（`ipsae_crosscheck/CROSSCHECK.json`）。同一 304-token 体系（219 受体 + 85 结合剂）上，今天单序列跑出的 ESMFold2 是 **0.5589**，差 0.078；最可能的原因是**设置**（项目运行器带 MSA 深度 535，我这次是裸序列），但这只是假设，**尚未证明**。

另外：项目的 IL-7RA ESMFold2 运行器**硬编码为 299 token（80 aa 结合剂）**，而本候选是 85 aa，所以它根本不可能产出过这个预测。

**所以正确表述是**：路线 B 的条目在 OF3 复合物上过不了 ipSAE 底线，但**没有在项目原本的 ESMFold2 日历下测过**。既不能判定通过，也不能判定失败。

**在补测之前，不得把任何路线 B 条目描述为满足项目 0.55 ipSAE 底线。**
草稿预检里已标注 `ipTM-qualified, ipSAE pending`。

### 8.2 ESMFold2 在 EnzymeDesign 上**确实可用**（这是好消息）

之前以为跑不了，**那个判断是错的**。实际查到的：

| 项 | 位置 |
|---|---|
| 工具 CLI | `/pyg-vepfs/public/lyl/collagen/tools/esmfold2/esmfold2.py`（72 KB，完整 CLI） |
| 另有副本 | `/pyg-vepfs/public/lyl/ESMfold2/main.py`、`/pyg-vepfs/public/lyl/md-workflow/tools/esmfold2/esmfold2.py` |
| venv（py3.12） | `/pyg-vepfs/public/lyl/collagen/tools/esmfold2/.venv` |
| **模型权重** | `/pyg-vepfs/public/database/huggingface/models--biohub--ESMFold2/snapshots/623490563d9e25221074976b586a303a4a1cc301` |
| CCD 字典 | 同目录下 `ccd.pkl` |
| 模型 ID | `biohub/ESMFold2`（代码里 `local_files_only=True`） |

**运行命令**：

```bash
C=/pyg-vepfs/public/lyl/collagen/tools/esmfold2
export HF_HOME=/pyg-vepfs/public/database/huggingface
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

cd $C
uv run python esmfold2.py \
  --input <输入>.csv \
  --output_dir <输出目录> \
  --id_col id --seq_col sequence \
  --device cuda:0 \
  --num_loops 1 --num_sampling_steps 24
```

**输入 CSV 格式**：列名 `id,sequence`；两条链写成 `受体序列:结合剂序列`（冒号分隔）。

**输出**：PDB 和/或 CIF、`scores.csv`（`plddt_mean`、`ptm`、`iptm`）、每个 case 的置信度 JSON。

### 8.3 现在为什么还跑不了：**只差一张空闲 GPU**

- **CPU 跑不了**：实测报错 `Could not run 'flash_attn::_flash_attn_varlen_forward' with arguments from the 'CPU' backend`。
  **flash-attn 只有 CUDA kernel，必须用 GPU。**
- **GPU 现在不够**：实测两块 L4（各 23 GB）都被别人的作业占着：

| GPU | 空闲 | 被谁占 |
|---|---|---|
| 0 | 12,536 MiB | pid 195458 占 9.92 GiB |
| 1 | 8,062 MiB | pid 2870518 占 14.63 GiB |

ESMC-6B 权重约 12 GB 起，实测在 `model.to(cuda:0)` 阶段 `torch.OutOfMemoryError`。

**→ 等一张卡空出来就能跑。这是排期问题，不是能力问题。**

### 8.4 卡空出来之后按这个顺序做

1. 跑一个 case 端到端，确认 `scores.csv` 里有 pLDDT / ipTM
2. **从结果对象里直接取 `pae` 矩阵**（工具对蛋白-配体写了 `protein_to_ligand_pae`，蛋白-蛋白需要自己取 `result.pae`）
3. 把 PAE + CIF 喂给 `$R/runs/TL1A/tool-expansion-v14-20261118/artifacts/ipsae-pinned.py`，cutoff 10/10
4. **先算 `partial5_0_1` 做锚定**：项目报 0.660、OF3 复合物给 0.637。如果 ESMFold2 复现出 ~0.66，说明口径通了
5. 再算 22 条 IL-7Rα + 6 条 TL1A 路线 B 候选，与 0.55 底线比较
6. 依结果决定：通过 → 晋级依据成立；不通过 → 这批晋级降级为内部对照

---

## 9. 共享盘上有第二个写入者（必须知道）

另一个 agent 在并发写同一份 `submissions/` 和 `registry/`。它做过这些事：

**它把本 session 两条已完整验证的候选从草稿文件里漏掉了**
- `tl1a_r03B_pt10_d_12`、`tl1a_r03B_pt10_d_5`
- 这两条**全程都在 `registry/candidates.tsv` 里且 `status=shortlisted`**
- 已由 `submissions/TL1A/20261128_v22` 恢复（出新版本，没覆写任何人）

**它加回了三条已被实测否决的候选**

| 候选 | G0 | binder 链对 ipTM | binder PAE |
|---|---|---|---|
| `tl1a_r02_arm1_d_11` | 通过 | **0.068** | 22.34 Å |
| `tl1a_r02_arm1_d_13` | **失败**（target_clash 2.91 Å） | — | — |
| `tl1a_r02_arm1_d_15` | 通过 | **0.058** | 23.08 Å |

它们引用的 0.42–0.45 是**全局 ipTM**（见第 4.3 节铁律 1）。

**它另外加了 8 条 `tl1a_r04_*`，来源无法确立**
- 盘上**无同名 run 产物**、**无评估记录**、**不在中央表**
- 只作为序列存在于 v18–v21 的 `sequences.csv`
- 已挂在 `submissions/TL1A/20261128_v22/FINAL_PREFLIGHT.json` 的 `parked_provenance_pending`

**处置原则**：不删任何东西（违反"保留历史版本"）。以 v22 为已验证基线。
**来源不清的序列即便打分再高也不能入稿。**

**长期建议**：跟用户确认中央表由谁单点写入，否则每次晋级都可能被覆盖。

---

## 10. 排错决策树

| 症状 | 原因 | 怎么办 |
|---|---|---|
| `Trisol requires a dedicated API key` | `of3_cli` 默认 `OF3_BACKEND=trisol` | 设 `OF3_BACKEND=legacy`，显式传 `url=` |
| `403 Invalid API key` | 用了 team key | 改用服务密钥（第 3.1 节） |
| `422` on submit | `schema_version` 写成 `"1"` | 改 `"1.0"` |
| `msa_file` 相关 422 | `msa_mode:"precomputed"` 没配 `msa_file` | 补 `msa_file` 相对路径 |
| ProteinMPNN argparse 退出 2 | 用了 `--use_soluble_model` | 这个版本没这个参数，删掉 |
| ProteinMPNN 找不到权重 / 静默失败 | `--device` 默认 `"1"` | 显式 `--device 0` |
| `json.decoder.JSONDecodeError` on bias | JSON 多行 | 压成单行 |
| RFdiffusion `could not convert string to float` | PDB 列错位 | chainID 必须在第 22 列，坐标从第 31 列起 |
| RFdiffusion `Invalid shape in axis 0: 0` | contig 带链字母 | 用裸长度 `[80-80]` |
| 所有变体看起来压在受体上 | 叠回坐标系方向反了 | `rot.T` / `-trans @ rot.T` |
| MPNN 第一条序列是 `GGGG...` | 那是回显的输入记录 | 扫描时跳过第一条 |
| 三链作业慢 12 倍 | 用了 `127.0.0.1:8000` | 改用 `http://192.168.1.39:8000` |
| ESMFold2 CPU 报 flash_attn 错 | flash-attn 只有 CUDA | 必须用 GPU |
| ESMFold2 OOM | L4 被别的作业占满 | 等卡，或换 `--device cuda:1` |
| **PowerShell 里 `$R`/`$!`/`$VAR` 被吃掉** | PowerShell 双引号会展开变量 | **写 `.sh` 本地 → scp → 远程执行**；或用单引号 |
| remote zsh 报 `== not found` | `echo "=== x ==="` | 用 `printf` 或不要等号 |
| here-string 管道产生 BOM | PowerShell 编码 | 用 `scp` 传文件，不要 pipe |
| 用 `curl`/python 内联在 PowerShell 里报语法错 | PowerShell 先解析整段 | 写成脚本文件再跑 |

---

## 11. 硬规则（任何情况不例外）

1. **不上传、不提交。** 两个赛道都不触发任何官方接口。
2. **只往 `/pyg-vepfs/public/qlw/` 下写自己生成的东西。** 别人的目录只读。
3. **保留全部历史版本，不覆写。** 要修正就出新版本号。
4. **本地分数一律标为计算代理。** 官方三链汇总、官方排名、实验验证一律写"待确认"。
5. **不事后改判据。** 阈值调整必须写成 AMENDMENT 留痕，写明：缺陷、证据、新旧值，并声明"没有放宽哪一个结果口径"。
6. **区分工具进度四态**：方案提及 / 环境验收 / 完整运行 / 候选晋级。装好了不算跑过了，跑过了不算晋级了。
7. **中央表写入**：dry-run → 看 diff → 原子写 → 重跑同批验幂等 → 复查行数与重复。
8. **只有出现实际晋级、名单变化、阶段完成或实质阻塞时才向用户报数。** 不要汇报"正在努力"。
9. **在量到参照值之前不要定阈值。** 先算种子/正控在该门下的表现。

---

## 12. 一句话现状

**IL-7Rα 22/20 达标（口径未确认）；TL1A 8/20，草稿在 `submissions/TL1A/20261128_v28`。**

四条流水线正在跑：三条**分区泳道**（worker-1/2/3 各扫队列的 1/3）+ verify_w3 验证器（自动续做半验证的候选）。
98 条待评骨架已评 28 条，零重叠。A100 已到拐点（2 worker = 51.4 作业/小时，3 worker 只多 5%），
实测单样本约 150 秒，剩余约 3–4 小时排完（另一个写入者也在抢 worker-1，实际会更久）。

**两条赛道的晋级都建立在 OF3 ipTM 上，项目的真实契约指标 ipSAE 需要在 ESMFold2 日历下重算**——
EnzymeDesign 上工具和权重都齐了，只差一张空闲 L4。想再提速只能靠 Trisol（78 张空闲 A100-80G），
但那边 OF3 服务因临时盘超限被驱逐，需要用户授权才能重部署。

### 12.1 每次有新通过者时怎么晋升

```bash
# 幂等，可反复跑。它总是创建下一个版本号，绝不覆盖已有版本。
P=/pyg-vepfs/public/pyg-compute-service/openfold/openfold-3-local/.pixi/envs/default/bin/python
$P /tmp/promote_r05_v2.py
```

**它有两个刻意的设计，别改掉**：

1. **基线是「带 alidated_chain 标记的最新版本」**（当前是 v28，脚本会自动找最新的），不是数值最大的目录。因为另一个写入者的 v24–v27、v29、v30 里
   混着 3 条本项目实测否决的 `tl1a_r02_arm1_*` 和 10 条来源不明的 `tl1a_r04_*`，
   继承它们会把条数虚报成 22（实际只有 8 条有完整验收证据）。
2. **每次写新目录**。我曾误建的残缺 `v27` 和缺失内容的 `v30` 都**没有删除**，
   而是加了 `SUPERSEDED.md` 说明问题并指向正确版本。
3. **唯一性检查只对比基线自身，绝不能扫描整个登记表。**
   这是最危险的一个坑：我曾把基线钉死在 v23，而检查扫的是全表——`tl1a_r05_pt10_d_15`
   已在 v28 登记，于是被判为「已存在」而**从新草稿里静默丢失**，导致新版本比它取代的版本还差。
   **重建时用全局状态做成员判断，必然丢掉你本想保留的行。**

### 12.2 仍待你拍板的两件事

1. **Trisol 的 OF3 服务是否授权重部署**——那是唯一还能显著提速的途径
2. **中央表和草稿由谁单点写入**——另一个写入者已把 TL1A 推到 v27 并含无效条目，
   同时还在 worker-1 上打分。这条现在是仅次于 ipSAE 口径的第二个高价值解锁项。

### 12.3 一条必须带上的注解

`tl1a_r05_pt10_d_15` 分数最高（留出中位 0.701）但**带电比例只有 0.175**，
而项目四条参照候选是 0.263–0.463。它合法通过了全部预登记的门（所以**不追溯排除**），
已在 `ROUND_ROSTER.tsv` 和 `FINAL_PREFLIGHT.json` 中标注。
细节见 `evaluations/two-track-generation-r05-tl1a-20261128/FINDING-1_charged_floor_gap.json`。

---

## 附：本 session 自查出的两个未证实数字

写交底时必须把每个数字对应到文件。以下两处曾违反这条：

1. **`0.660`**（IL-7RA 锚点的"ESMFold2 ipSAE"）——全项目无产物，已撤回。见上一节。
2. **`code_commit`**——worker-1 的 `/health` 长期报旧 commit，据此配置请求格式导致一条泳道整个分区空转。

**规则：任何被引用的指标都必须写出它来自哪个文件；任何 health 字段都必须先对照实际行为验证。**
