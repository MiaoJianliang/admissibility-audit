---
name: dor-multiple-testing
layer: B 差异与统计
source: 口径
status: skeleton
---

# dor-multiple-testing

**职责**：BH/Bonferroni/IHW 多重校正
**输入**：p 值向量
**输出**：q 值表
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
