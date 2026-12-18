# 评估

一次评估一个目录：`evaluations/<靶点>/<evaluation_id>/`。

```text
evaluation_manifest.json
config.yaml
structures/
raw_scores/
summary.tsv
```

`evaluation_id` 示例：`TL1A_E20261106A_000123`。

官方管线未确认时，`evaluation_role` 写 `proxy_evaluation`。官方单 seed、单 sample 的分数，不能用多次预测里的最高分代替。多次预测记为 `robustness`。结构和原始分数默认不进 Git，索引写在 `registry/evaluations.tsv`。
