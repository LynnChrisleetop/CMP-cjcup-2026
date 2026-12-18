# CPU 准备工具

以下工具已实现并在当前 CPU 主机验收；命令在项目根目录运行。

| 工具 | 用途 |
|---|---|
| prepare_target_inputs.py | 原有靶点准备及 10 类自测 |
| validate_inputs.py --out reports/recheck.json | 归档输入/输出哈希、官方范围切片、逐位映射及 TL1A 小试检查 |
| review_tl1a_hotspots.py | 当前热点表面暴露及三聚体距离复核，不修改热点 |
| check_sequence_compliance.py input.fasta --out reports/sequence-check.json | minibinder 的 40–100 aa 基础检查、非法字符和重复；不是最终合规认证 |
| build_pilot_bundle.py --out reports/bundles/NEW_NAME | 生成新目录及 tar.gz；拒绝覆盖现有包，不上传 |
| preflight_bindcraft.py --source PATH --params PATH --require-gpu | 必须在最终执行环境运行的依赖、权重和 JAX GPU 检查 |
| run_bounded_bindcraft.py | 核对源码哈希后，在内存中加入最多两次循环尝试的限制 |
| build_bindcraft_environment.sh | 在 CPU 主机构建可打包的 CUDA 依赖环境；GPU 可用性仍待验收 |
| prepare_af2_weights.py | 官方权重断点续传、大小与 MD5 校验、安全解包、逐文件 SHA256 |
| test_cpu_preparation.py | 5 项行为测试，覆盖长度边界、非法/重复序列、空输入、失败尝试上限、输入损坏 |

运行包入口 run.sh 另设两小时墙钟上限。没有候选时不向 registry 写入任何伪造记录。
目前尚未实现候选入库、聚类和官方 CSV 导出；这些需要实际输出及官方模板后才能验收。
环境构建和权重下载的实际结果以 docs/CPU准备进展_2026-11-11.md 为准，存在脚本不代表安装完成。
