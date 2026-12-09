---
name: dor-meta-sensitivity
layer: C 跨队列
source: 口径
status: skeleton
---

# dor-meta-sensitivity

**职责**：留一队列敏感性
**输入**：合并结果
**输出**：敏感性表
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
