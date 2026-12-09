---
name: dor-audit-lipidome
layer: K 报告与审计
source: 自有（审计模块与技能匹配）
status: implemented
---

# dor-audit-lipidome（脂质组结论的审计匹配）

- `claim_type`: 方向性存在（单脂质或类别）
- `requires`: 分组、组织/体液、平台、脂质命名规范、样本量
- `checks`: ①命名空间（脂质命名可比）②覆盖度（该脂质在几个队列被测）④规则可用性（阈值口径与置换 FPR）
- **③ 队列独立性：脂质组常为单队列 → 返回 `cannot_audit`，不得声称跨队列**
- **⑤ 冲突：类别层面方向冲突按"情境依赖"报告，不平均**
- 裁决词表：确证级 / 探索级 / 情境依赖 / 不可判定
