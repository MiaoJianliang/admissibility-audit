---
name: dor-catalog-schema
layer: L 基础设施
source: 自有
status: skeleton
---

# dor-catalog-schema

**职责**：数据目录 schema
**输入**：catalog
**输出**：schema 校验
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
