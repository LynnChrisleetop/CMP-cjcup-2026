# 提交包

一次冻结提交一个目录：`submissions/<靶点>/<submission_version>/`。版本示例：`20261128_v01`。

```text
sequences.csv
design_summary.md
candidate_mapping.tsv
manifest.json
checksums.sha256
receipts/
```

`sequences.csv` 必须按官网真实模板导出。`receipts/` 可能含身份信息，默认不进 Git。状态只用：`prepared`、`uploaded_draft`、`confirmed_submitted`、`superseded`、`uncertain`。保存草稿不算参赛完成。
