# Package manifest

| 目录 | 内容 | 文件数 |
|---|---|---|
| `code/` | `agent_run.py`（唯一入口：模块→统计→校准→裁决→候选→trace）、`modes/`、`agent/` | 见下 |
| `benchmark/` | 四类测试：`run_benchmark.py`、缺陷植入、消融、留一、校准对照；**冻结的 `sd_null_by_k_human5.csv`** | 见下 |
| `skills/` | 与审计相关的技能定义（仅保留本论文涉及的 20 类） | 20 |
| `docs/` | `fields.md`（16 字段字典） | 1 |

## 复现路径

```
python benchmark/run_benchmark.py      # 四类测试，输出 results/benchmark/*
python code/agent_run.py --tissue all --k-min 3   # 主结果，输出 results/agent_run/*
```

## 不放的东西

- 表达矩阵（来自 GEO，按其条款获取）；
- 中间缓存（`__pycache__`、`.venv`）；
- 与本文无关的 92 个技能（保留在开发仓库）。
