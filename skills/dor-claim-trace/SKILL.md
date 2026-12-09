---
name: dor-claim-trace
layer: K 报告与审计
source: 审计
status: skeleton
---

# dor-claim-trace

**职责**：结论-证据追溯表
**输入**：所有产物
**输出**：trace 表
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
