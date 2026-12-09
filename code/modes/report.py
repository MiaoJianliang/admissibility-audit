"""Mode: report — assemble an internal DOR target-discovery report (Markdown).

Reads whatever result tables exist (reliability, meta_conflict, triangulation,
evidence_gate, voi) and writes a structured REPORT.md.

CLI:  python -m modes.report --out results/REPORT.md
"""

from __future__ import annotations

import argparse
import os
import sys
from datetime import date

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def _load(path):
    p = os.path.expanduser(path)
    return pd.read_csv(p) if os.path.exists(p) else None


def _md(df):
    try:
        return df.to_markdown(index=False)
    except Exception:  # noqa: BLE001
        return "```\n" + df.to_string(index=False) + "\n```"


def run(out=os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/REPORT.md", top=25, label=None, meta_dir=None):
    meta_dir = os.path.expanduser(meta_dir or os.environ.get(
        "DOR_META_DIR", os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/meta"))
    rel = _load(os.path.join(meta_dir, "reliability.csv"))
    mc = _load(os.path.join(meta_dir, "meta_conflict.csv"))
    tri = _load(os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes/triangulation.csv")
    voi = _load(os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/voi/voi_ranking.csv")

    title = "# DOR 靶点发现报告（内部）"
    if label:
        title += f" · {label}"
    L = [title, "",
         f"_生成日期: {date.today().isoformat()} · 状态: **exploratory**（未验证）_", ""]

    L += ["## 1. 数据", ""]
    L.append(f"- meta 结果目录: `{meta_dir}`")
    L.append(f"- 证据表: reliability n={0 if rel is None else len(rel)} · "
             f"meta_conflict n={0 if mc is None else len(mc)}")
    L.append("- 队列清单: `catalog/final_dor_set.csv`（DOR 相关）")
    L.append("")

    L += ["## 2. 候选靶点（按证据排序）", ""]
    src = rel if rel is not None else (mc if mc is not None else tri)
    if src is not None:
        cols = [c for c in ("id", "symbol", "meta_z", "meta_effect", "n_cohorts",
                            "resolution", "empirical_p", "empirical_q",
                            "reliability_class", "conflict") if c in src.columns]
        s = src.sort_values("empirical_p") if "empirical_p" in src.columns else src
        L.append(_md(s.head(top)[cols]))
    else:
        L.append("_无结果表（先跑 modes / run_plan）_")
    L.append("")

    L += ["## 3. 冲突（显式标记，不平均）", ""]
    if mc is not None and "conflict" in mc.columns:
        con = mc[mc["conflict"] == True]  # noqa: E712
        L.append(f"- 冲突靶点: **{len(con)}**")
        if len(con):
            L.append(_md(con[["id", "resolution", "n_up", "n_down"]].head(15)))
    else:
        L.append("_无冲突表_")
    L.append("")

    L += ["## 4. 下一步取证建议（voI）", ""]
    if voi is not None:
        L.append(_md(voi.head(5)[["layer", "total_voi", "n_covered"]]))
    else:
        L.append("_无 voI 表_")
    L.append("")

    L += ["## 5. 图", ""]
    figdir = os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/figures")
    figs = sorted(os.listdir(figdir)) if os.path.isdir(figdir) else []
    L += [f"- {f}" for f in figs] or ["_无图_"]
    L.append("")

    L += ["## 6. 限制与边界", "",
          "- 全部为 **exploratory**，未湿实验验证。",
          "- 真实复制基准对判据敏感；样本量小。",
          "- 不得用于临床诊断/治疗决策。", ""]

    path = os.path.expanduser(out)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w", encoding="utf-8").write("\n".join(L))
    return {"mode": "report", "out": path}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/REPORT.md")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--meta-dir", help="meta results dir (default: $DOR_META_DIR or results/meta)")
    ap.add_argument("--label", help="stratum label in the title")
    a = ap.parse_args()
    print(run(a.out, a.top, a.label, a.meta_dir))


if __name__ == "__main__":
    main()
