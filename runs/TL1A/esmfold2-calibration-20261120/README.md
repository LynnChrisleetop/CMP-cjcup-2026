# TL1A ESMFold2 四条标准 MSA 复评

候选为 d20_v12_02、d20_v12_07、alt80_design_3_0、v20_p74N（低分对照）。来源为历史归档，候选序列未变更。
输入使用 180 aa TL1A 三聚体及现有目标 A3M（1024 条），设计链仅自身序列。
实现锁定 Biohub/esm 42fc6babbfe499aeb42beaba232376d4e811bd71 与 biohub/ESMFold2 69869f737beffec5294845ede23db5fc0b4f509e。完整支持 MSA 的公开版本。自选 seed 42，1 个样本、20 loops、200 diffusion steps，无模板。官方确切权重、seed、推理参数和评分剪裁仍未知，输出用于内部比较。
controller-status.json 记录当前依赖、下载和推理状态。完成后输出 summary.json 和 predictions/（结构、原生 PAE 与评分）。无需把参赛序列发送给公开第三方服务。
CUDA 安装首次遇到网络超时，已按同一依赖配置重试。权重尚未下载完成前不会消耗 GPU。首次部署使用 L4 与 BF16，显存是否充足需实测。
