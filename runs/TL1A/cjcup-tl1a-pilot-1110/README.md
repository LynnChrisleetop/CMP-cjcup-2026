# TL1A BindCraft 小试

任务名：`cjcup-tl1a-pilot-1110`  
任务 ID：`2120154880554315776`  
提交：2026-11-10 22:01（Asia/Shanghai）  
任务 `cjcup-tl1a-pilot-1110` 已失败，没有生成序列。镜像里只有 BindCraft 源码和 Miniconda 3.13，`/root/miniconda3/envs` 是空的，没有 pandas、JAX、PyRosetta 或 ColabDesign。基础 Python 和名为 BindCraft 的 conda 环境都不能运行 `bindcraft.py`。

另有一次环境检查 `cjcup-tl1a-envprobe-1110`，确认了上面的目录情况。

输入 PDB 和配置已经放在 `changjiang-cup-2026-tl1a-pilot:1`。要真正开跑，需要先有一个装好依赖和 AlphaFold2 权重的镜像。

这是有界小试，不是正式候选。

| 项 | 值 |
|---|---|
| 镜像 | `registry.dp.tech/davinci/bindcraft:20251220175754` |
| GPU | pygmalion / `w1` / 1 张 `NVIDIA A100-SXM4-80GB` |
| 数据集 | `changjiang-cup-2026-tl1a-pilot:1` |
| 基座模型引用 | `changjiang-cup-2026-platform-ref:1` |
| 输入 PDB | `targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb` |
| 链 | A,B,C，作者编号 17–180。N 端 1–16 无坐标，没有补 |
| 热点 | A35–A39。链 A 上离 B、C 较远的一段，用来避开亚基界面。不是官方结合位点 |
| 长度 | 70–90，每次轨迹随机抽一个长度 |
| 停止 | 接受 1 条，或跑完 2 条轨迹 |

输出在任务的 `/trisol/output/design`。平台临时副本约 7 天后删除，结束后要下载到 `runs/TL1A/`。
