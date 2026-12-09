---
name: dor-metadata-schema
layer: A 数据与质控
source: 审计输入
status: skeleton
---

# dor-metadata-schema

**职责**：层元信息字段的 schema 校验
**输入**：metadata json
**输出**：schema 校验报告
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
