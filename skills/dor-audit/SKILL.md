---
name: dor-audit
layer: K 报告与审计
source: 自有（审计编排）
status: implemented
---

# dor-audit（审计编排）

**职责**：对任一跨队列结论执行五项检查并给出裁决。**不通过即弃权**，输出触发项与升级路径。
**输入**：结论（基因集 + 队列集合 + 所用合并规则）、数据库层元信息。
**输出**：`{verdict, trigger, evidence_level, needs_upgrade}` + 审计留痕。
**工具**：`modes/audit_layer.py`、`modes/audit_tuple.py`、`modes/evidence_gate.py`；子 skill 五项。

## 执行顺序（固定）

```
1 dor-audit-namespace   硬失败 → 立即弃权
2 dor-audit-coverage    硬失败 → 立即弃权
3 dor-audit-dependency  软失败 → 记入留痕，按簇数重算自由度
4 dor-audit-rule        硬失败 → 该规则的结论不予采纳
5 dor-audit-conflict    方向不一致 → 情境依赖 / 弃权
→ 裁决
```

## 裁决规则

| 条件 | 裁决 |
|---|---|
| 五项全通过 | **通过**（可下结论） |
| 仅 4 通过但 q 未过多重校正 | **仅探索级** |
| 命名空间未清洗 / 覆盖不足 / 规则不可用 | **弃权** |
| 方向不一致或异质性超限 | **情境依赖**（按情境报告） |

## 输出模板

```
verdict: 通过 | 仅探索级 | 情境依赖 | 不可判定
trigger: <失败项>
evidence_level: exploratory
needs_upgrade: 独立同情境队列 / 正交模态 / 遗传学证据
trace: 规则=<> 规则FPR=<> 有效独立来源=<> 清洗前宇宙=<> 清洗后宇宙=<>
```
