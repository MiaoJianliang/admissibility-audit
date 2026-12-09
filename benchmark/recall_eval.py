#!/usr/bin/env python3
"""Recall evaluation — how many curated positive-control (gold) genes the graded
output recovers, and how recall responds to relaxing the reliability gates.

The reliability grader is precision-first (triple gate + conservative genome
null), so its false-negative rate is the open question. This script measures it:
given a curated gold set (e.g. POI causal genes), it reports how many gold genes
are even screened (coverage) and how many reach each reliability class, then
sweeps the empirical-q and I2 gates to show the recall/precision trade-off.

Gold sets are positive controls only (curated, incomplete); precision against
them is a lower bound and is reported as "gold-precision" to make that explicit.

CLI:
    python benchmark/recall_eval.py --meta results/meta_curated_mouse \
        --gold knowledge/gene_sets/poi_causal.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def load_gold(paths: list[str]) -> set[str]:
    genes: set[str] = set()
    for p in paths:
        d = json.load(open(os.path.expanduser(p), encoding="utf-8"))
        for k, v in d.items():
            if isinstance(v, list):
                genes.update(str(x).upper() for x in v)
    return genes


def gated(std_q, meta_z, emp_q, i2, emp_thr, i2_thr):
    if std_q < 0.05 and emp_q < 0.1 and i2 < 0.5:      # strict (robust)
        return "robust"
    if std_q < 0.05 and emp_q < emp_thr and i2 < i2_thr:  # relaxed (sensitive)
        return "sensitive"
    if std_q < 0.05:
        return "suggestive"
    if abs(meta_z) > 2 or emp_q < 0.2:  # fragile arm mirrors modes/reliability.py
        return "fragile"
    return "unreliable"


def recall_at(df: pd.DataFrame, gold: set[str], classes: set[str]) -> tuple[int, int]:
    ids = df["id"].astype(str).str.upper()
    gold_df = df[ids.isin(gold)]
    hit = gold_df[gold_df["_cls"].isin(classes)]
    return len(hit), len(gold_df)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta", default="results/meta_curated_mouse", help="meta dir with reliability.csv")
    ap.add_argument("--table", help="explicit reliability.csv (overrides --meta)")
    ap.add_argument("--gold", action="append", default=[], help="gold gene-set json (repeatable)")
    a = ap.parse_args()

    table = a.table or os.path.join(a.meta, "reliability.csv")
    df = pd.read_csv(os.path.expanduser(table))
    gold = load_gold(a.gold or [os.path.join(ROOT, "knowledge/gene_sets/poi_causal.json")])
    screened = set(df["id"].astype(str).str.upper())

    covered = gold & screened
    report = {
        "table": table,
        "n_screened": len(df),
        "n_gold": len(gold),
        "gold_screened": len(covered),
        "coverage": round(len(covered) / len(gold), 3) if gold else None,
    }

    # baseline classes as graded by the pipeline
    df["_cls"] = df["reliability_class"]
    hits = {}
    for name, classes in [
        ("robust", {"robust"}),
        ("suggestive", {"robust", "suggestive"}),
        ("fragile", {"robust", "suggestive", "fragile"}),
    ]:
        h, n = recall_at(df, covered, classes)
        hits[name] = {"hit": h, "of": n, "recall": round(h / n, 3) if n else None}
    report["baseline_recall"] = hits

    # gate sweep (class recomputed from raw columns; fragile arm held fixed)
    sweep = []
    for emp_thr in (0.1, 0.2, 0.3):
        for i2_thr in (0.5, 0.7, 1.0):
            cls = [gated(r["std_q"], r["meta_z"], r["empirical_q"], r["I2_proxy"], emp_thr, i2_thr)
                   for _, r in df.iterrows()]
            d2 = df.copy()
            d2["_cls"] = cls
            h, n = recall_at(d2, covered, {"robust"})
            hs, _ = recall_at(d2, covered, {"robust", "sensitive"})
            n_robust = int((d2["_cls"] == "robust").sum())
            n_sens = int((d2["_cls"].isin(["robust", "sensitive"])).sum())
            sweep.append({"emp_q": emp_thr, "I2": i2_thr,
                          "robust_hit": h, "robust_n": n_robust,
                          "recall": round(h / n, 3) if n else None,
                          "sensitive_hit": hs, "sensitive_n": n_sens,
                          "recall_sensitive": round(hs / n, 3) if n else None})
    report["sweep"] = sweep

    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
