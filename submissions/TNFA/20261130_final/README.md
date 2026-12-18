# TNF-α VHH 提交包（20 条）

状态：**本地准备完成，未上传、未提交。** 官方预检未运行。

## 文件

| 文件 | 用途 |
|---|---|
| `sequences.csv` | 主交付：`index,name,sequence,length` |
| `sequences.fasta` | 同样内容的 FASTA，若上传页要求 FASTA 可直接用 |
| `design_summary.md` | 规则要求的设计方法摘要 |
| `candidate_mapping.tsv` | 每条序列的依据：分数、诱饵、物理、表位、CDR、哈希 |
| `FINAL_PREFLIGHT.json` | 状态、计数、已知缺口 |
| `SHA256SUMS` | 完整性校验 |

## 上传时必须确认的两件事

1. **CSV 列名**。官网真实模板的列名、编码、ID 规则始终没有取得。
   本文件的列名是自描述的（`index,name,sequence,length`），
   若模板要求不同列名或顺序，需按模板重排；序列本身不受影响。
2. **摘要格式与字数**。`design_summary.md` 未按任何未确认的字数限制裁剪。

上传、确认提交是队伍本人的动作；本目录不含任何提交回执。
