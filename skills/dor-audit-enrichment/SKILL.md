---
name: dor-audit-enrichment
layer: K 报告与审计
source: 自有（审计模块与技能匹配）
status: implemented
---

# dor-audit-enrichment（富集结论的审计匹配）

- `claim_type`: 富集
- `requires`: 背景基因集定义、宇宙大小、基因覆盖度、检验方法与校正
- `checks`: ①命名空间 ②覆盖度（通路内基因被测量比例）④规则可用性（背景与检验是否匹配）
- **③ 独立性：单数据集富集 → `cannot_audit`**
- **⑤ 冲突：通路间重叠导致"伪一致"，须报告通路重叠率**
- 裁决词表：可报告 / 仅探索级 / 不可判定
