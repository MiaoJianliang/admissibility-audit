---
name: dor-error-taxonomy
layer: L 基础设施
source: 自有
status: skeleton
---

# dor-error-taxonomy

**职责**：错误分类学与返回码
**输入**：—
**输出**：码表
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
