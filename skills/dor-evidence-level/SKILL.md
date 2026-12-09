---
name: dor-evidence-level
layer: K 报告与审计
source: 审计
status: skeleton
---

# dor-evidence-level

**职责**：证据等级（探索/内部/外部复现）
**输入**：结论 + 证据
**输出**：等级 + 升级路径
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
