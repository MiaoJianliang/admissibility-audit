---
name: dor-rule-fpr
layer: C 跨队列
source: 审计检查4
status: skeleton
---

# dor-rule-fpr

**职责**：各合并规则的置换 FPR（按 k 分层）
**输入**：逐队列统计量
**输出**：FPR 表
**工具**：N

## 返回契约
`{status, verdict, trigger, evidence_level, needs_upgrade}`；`evidence_level` 固定 `exploratory`。
缺失时返回 `status: "missing"` 并指明缺哪一项。

## 失败返回
- `missing:<field>` — 必需输入缺失
- `needs_confirmation` — 模态/口径需人工确认
- `not_implemented` — 尚未实现

## 出处
本项目自有
