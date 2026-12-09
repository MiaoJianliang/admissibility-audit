---
name: dor-cohort-gate
layer: A 数据与质控
source: 审计前置
status: skeleton
---

# dor-cohort-gate

**职责**：准入台账强制生效，排除项不得回流
**输入**：准入标准 + 台账
**输出**：exclusions_applied.csv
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
