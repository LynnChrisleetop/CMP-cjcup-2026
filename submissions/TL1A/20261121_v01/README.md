# TL1A 提交草稿

- sequences.csv：两条现有主备选。已通过官网公开前端的 CSV 校验，未上传到赛事账号。alt80 和低分对照仅用于内部复评。
- design_summary.md：方法摘要正文，可粘贴到官网方法学摘要输入框。
- candidate_mapping.tsv：内部候选 ID 与角色记录。
- manifest.json：草稿、校验及未验证状态。
- checksums.sha256：校验上述四个文件。

依据：公开官网前端发布文件 index-BZIjDIfc.js 的上传校验函数。表头包含 name、sequence，名称 1–64 字符且不重复，40–100 aa，标准氨基酸，每赛道最多 20 条。方法学摘要文本上限 8000 字。官网当前没有在公开前端看到参赛序列模板下载入口，登录后的正式下载模板和后端校验仍待确认。此包也未经过官方冻结参考库的新颖性校验。

赛事规则：https://aiprotein.sjtu.edu.cn/rules
状态：prepared，未上传、未提交。
