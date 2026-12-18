# 生成运行

某个赛道真正开始生成时，再建 `runs/<靶点>/<run_id>/`：

```text
run_manifest.json
resolved_config.yaml
logs/
raw_outputs/
```

`run_id` 示例：`TL1A_20261105T090000+0800_BC01`。一次运行固定靶点版本、模型版本和主要配置。中断后续跑要写明是从检查点恢复还是新运行。重复输出并入已有候选，不计入新增设计。

原始输出默认不进 Git。清单、配置和日志摘要保留。
