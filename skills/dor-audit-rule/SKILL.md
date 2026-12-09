---
name: dor-audit-rule
layer: K 报告与审计
source: 自有（审计检查 4）
status: implemented
---

# dor-audit-rule（规则可用性）

**职责**：对每条合并规则报告**置换实测假阳性率**，按覆盖度分层；超标规则标记不可用。
**输入**：逐队列统计量（p 与效应量）、候选规则列表、置换次数 B。
**输出**：`FPR(k)` 表、`SD_null(k)`、规则的可用/不可用标记。
**工具**：`frameworks/two_checks.R`（A 段）、`frameworks/fpr_baselines.R`；`Z/SD_null(k)` 矫正。
**判据**：FPR 显著高于名义（如 >10%）→ 不可用；未矫正的 `|Z|≥1.96` 不可直接使用。
**失败返回**：`missing:null_draws`。
**实证**：`SD_null(k)=1.05–1.50`；未矫正拒绝率 7.2%–19.8%；Fisher 38.8%（不可用）；矫正 + BH 下 q<0.05 的基因 **0/41,707**。
**注意**：置换须**同时打乱符号与幅值**（只打乱 p 会低估方差）。
