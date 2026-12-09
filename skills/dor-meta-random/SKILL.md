---
name: dor-meta-random
layer: C 跨队列
source: metafor
status: skeleton
---

# dor-meta-random

**职责**：随机效应合并（DL/REML）
**输入**：逐队列统计量
**输出**：合并结果
**工具**：W

## 返回契约
`{status, verdict, trigger, evidence_level, needs_upgrade}`；`evidence_level` 固定 `exploratory`。
缺失时返回 `status: "missing"` 并指明缺哪一项。

## 失败返回
- `missing:<field>` — 必需输入缺失
- `needs_confirmation` — 模态/口径需人工确认
- `not_implemented` — 尚未实现

## 出处
本项目自有
