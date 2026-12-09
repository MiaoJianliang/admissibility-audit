# Agent 底座设计（对齐 DOR 领域工作）

## 一、借鉴对方的三点（不复制代码）

| 他们的做法 | 我们的落法 |
|---|---|
| cohort QC gate（逐队列准入） | `tools/gate.py`：元信息校验，缺字段 → `missing:<field>` |
| LOSO / **LOCO**（留一稳健性） | `tools/loco.py`：裁决级 LOCO（删一队列重算），输出 `stable/sensitive` |
| parameter / seed manifests + provenance | `agent/trace.py`：每次运行写 `trace.json`（参数、种子、SD_null 版本、面板版本、输入哈希） |
| claim boundaries | 每条裁决带 `claim_scope`：可断言的范围（表型/部位/k/证据级） |

## 二、五层底座（代码形状）

```
agent/
  cli.py        # 入口：run / audit / loco / trace
  core.py       # 工具注册表（JSON in → JSON out），确定性，无 LLM 也能跑
  roles.py      # 6 角色契约（输入/输出/失败码）
  llm.py        # LLM 适配器（可插拔；无 key 时走 deterministic planner）
  trace.py      # 谱系：参数 + 种子 + 版本 + 输入哈希 + 裁决
  tools/
    gate.py     # 准入检查（元信息）
    stats.py    # 合并 / SD_null / q
    loco.py     # 裁决级 LOCO
    report.py   # 输出 verdicts.csv / candidates.csv
```

## 三、关键设计

1. **确定性核 + 可插拔 LLM**：所有数值计算在 `core`/`tools` 里，LLM 只做**规划与解释**，不产生数字；
2. **契约先行**：角色只交换带 schema 的 JSON，失败返回码固定 7 个；
3. **谱系强制**：任何输出必须带 trace（参数、种子、版本、哈希），否则视为契约违约；
4. **弃权是一等输出**：`verdict` 五值，缺一即 contract_violation。

## 四、与对方的分工（写进论文）

- 他们：把 DOR 跨队列分析**做对**（可复现、稳健、边界清楚）；
- 我们：判定**哪些结论可以给出**（准入 + 弃权），并且这套判定**在底座上可执行、可迁移**。
