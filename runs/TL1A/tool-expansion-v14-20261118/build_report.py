
from pathlib import Path
import json,hashlib,sys,datetime
r=Path(__file__).resolve().parent
artifact=r/'artifacts'
def read(p,default=None):return json.loads(p.read_text()) if p.exists() else default
mol=[x for x in read(r/'new-engine-scores.json',[]) if x['engine']=='Mol-1']
short=read(artifact/'panel/new-engine-scores.json',[])
full=read(artifact/'panel-full/new-engine-scores.json',[])
combined=[{**x,'protocol':'20 cycles/200 steps, seed42, L4'} for x in mol]+[{**x,'protocol':'3 loops/50 steps, seed42, A100'} for x in short]+[{**x,'protocol':'20 loops/200 steps, seed42, A100'} for x in full]
(r/'engine-comparison.json').write_text(json.dumps(combined,indent=2))
lines=['# V14 工具接入与验证报告','','保留 d20_v12_02 主选、d20_v12_07 备选及历史对照。本报告区分运行验收与候选有效性；结构预测不能替代实验结合验证。','',
'## 已找到并接入的工具','',
'- Mol-1：复用 qlw/Nuclease-bench/mol1_20261118；原库与原核酸酶 benchmark 不修改。通过任务内适配器导出完整 PAE，实测三个 TL1A 四链复合物。',
'- ESMFold2：已拉取 macroversus/ESMFold2。采用完整 MSA 模型、上游 EsmFold2HFAdapter 适配多链输入，并保存原生坐标、PAE、链映射。Fast 版本不替代本轮目标 MSA 验证。',
'- RFdiffusionMPNN_APP：已拉取内部仓库；其设计核心为 Foundry/RFdiffusion3。实际运行采用固定版本官方 Foundry，避免 UI 评分被误当成结合验证。',
'- SolubleMPNN：之前 V8–V13 已使用；另拉取官方 ProteinMPNN 及 soluble 权重，CPU CLI 小试生成两条 80 aa 序列，ABC 靶标固定、仅设计 D。',
'- RFdiffusion v1：官方源码已拉取并记录版本；本轮未安装其独立旧环境，也未宣称其推理验收通过。','',
'## 验证输入与限制','',
'三条统一对照：d20_v12_02、d20_v12_07、alt80_design_3_0。靶标 180 aa × 3，binder 80 aa；标准目标 A3M 1024 条，binder query-only，无模板。目标 MSA SHA256：5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0。',
'PAE 与 CA/残基索引、链序列、pLDDT 尺度逐项检查通过后才运行冻结的 ipSAE 脚本。报告取 binder 与三个靶标副本的最大成对 ipSAE；整体 ipTM 可能被靶标三聚体主导，不代表 binder 界面成功。',
'新引擎仅一个随机种子；AF2/OF3 历史结果是多模型/多种子结果，不能将本表当作准确率排名或严格速度基准。ESMFold2 小试与加强复核均为明确指定参数，不宣称与赛事/平台未来配置完全等同。','',
'| 引擎 / 协议 | 候选 | binder pLDDT | ipSAE10 | ipSAE15 |','|---|---|---:|---:|---:|']
for x in combined:lines.append(f"| {x['engine']} / {x['protocol']} | {x['id']} | {x['binder_pLDDT']:.2f} | {x['ipSAE_10_max_binder_pair']:.4f} | {x['ipSAE_15_max_binder_pair']:.4f} |")
lines+=['','## 修复与可复现性','',
'- Mol-1 默认包装器不导出详细置信度，已在本轮包装器打开导出；原 benchmark 未改。',
'- ESMFold2 原始 HF forward 是 trunk-only，改为包内官方 HFAdapter，输入与原生置信度映射检查通过。',
'- A100 避免安装器隐式升级 CUDA 13，固定 torch 2.11.0+cu128、esm 3.4.3、transformers 5.21.0。',
'- RFdiffusion3 固定 AtomWorks 3.0.1 / Biotite 1.6.0，匹配其 covalent-modification 构造接口；3.0.4 和 3.1.0 的不兼容尝试日志保留。',
'- 初次 RFdiffusion3 下载残缺且旧哈希只反映残片，已明确标记无效。完整权重通过固定公共镜像取得，验证 2690316669 字节、SHA256、全 ZIP CRC，并与官方源首尾各 65536 字节核对；不声称官方发布了完整哈希。',
'- 源码 commit、运行命令、输入、日志、原始输出、失败记录均保留。本轮未覆盖历史轮次。',
'','## 推荐使用方式','',
'优先把 RFdiffusion3 用于独立骨架/表位拓展，接 SolubleMPNN 和结构/序列初筛，再用标准目标 MSA 的 AF2/OF3 验证；ESMFold2/Mol-1 用于重点候选的跨模型复核。不要把所有模型串到每条初始序列上，也不要把更多模型的高低分直接平均为结合能力。','',
'## 来源','',
'- https://github.com/molence/Mol-1',
'- https://github.com/dauparas/ProteinMPNN',
'- https://github.com/RosettaCommons/foundry',
'- https://github.com/RosettaCommons/RFdiffusion',
'- https://github.com/Biohub/esm',
'- 内部源码：macroversus/ESMFold2、macroversus/RFdiffusionMPNN_APP、macroversus/Mol-1',
'- 权重镜像为 LevinHarness/rfdiffusion3-assets，revision d67069556d40548f83fae78a7b2ef1ca096435d6；非官方镜像，来源与验证范围见权重记录。','']
(r/'REPORT.md').write_text('\n'.join(lines))
print('report drafted from available artifacts',len(combined))
