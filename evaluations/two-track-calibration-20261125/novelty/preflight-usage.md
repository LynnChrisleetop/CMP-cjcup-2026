# 对新晋级候选使用本地预检

在共享工程的评估目录下运行。参数 `--track` 明确选择 TL1A 或 IL7RA。输入可以是内部 FASTA、TSV 或 CSV。表格默认列为 `name` 和 `sequence`，可用 `--id-column` 和 `--sequence-column` 指定实际列名。序列仅在共享机器上读取。脚本不发起外部请求。

```bash
PY=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
NOV=evaluations/two-track-calibration-20261125/novelty
"$PY" "$NOV/preflight_candidates.py" --track TL1A --input /absolute/private/promoted.fasta \
    --draft-version 20261125_v07 --output-name tl1a-first-promoted
"$PY" "$NOV/preflight_candidates.py" --track IL7RA --input /absolute/private/promoted.tsv \
    --id-column candidate_id --sequence-column sequence --output-name il7ra-first-promoted
```

每个结果写入 `novelty/preflights/<output-name>.json`。旧报告不会被覆盖。逐候选列包括长度、序列哈希、重复和同靶点阈值证据。报告不保存原始候选序列。若输入顺序可用来决定先后，先放优先保留的候选。脚本同时检查已保留草稿、同一批输入中排在前面的候选、PDB 和 Swiss-Prot 的精确重复，以及目标专利参考和 IL7RA 公开阳性库。参考文件哈希和被查草稿的哈希随结果保存。

`conflict_review` 应在进入新草稿前复核。若是两条高覆盖的精确片段重复，优先保留预先决定的候选并记录备选。参考分子类别未确认的高相似命中标为 `reference_identity_review`。可用本地库未发现冲突时，官方新颖性仍未验证。

```bash
"$PY" "$NOV/verify_v07.py"
```

该检查核对两份 20261125_v07 的候选数、序列哈希、审计来源和草稿校验和，不修改草稿。TL1A 预检表包含已转入备选储备的旧行供追溯。
