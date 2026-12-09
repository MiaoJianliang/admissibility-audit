---
name: dor-effect-size
layer: B 差异与统计
source: 口径
status: skeleton
---

# dor-effect-size

**职责**：效应量与置信区间
**输入**：DE 表
**输出**：效应量表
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
