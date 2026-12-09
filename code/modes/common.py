"""Shared helpers for omics analysis modes.

One convention across modes: every mode returns a table with columns
    <id_col>, direction (+1 up / -1 down / 0), log2FC, pval, fdr
so the triangulation mode can join layers by direction.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        i = n - rank
        prev = min(prev, p[idx] * n / i)
        q[idx] = prev
    return q


def differential(
    df: pd.DataFrame,
    case_cols: list[str],
    control_cols: list[str],
    id_col: str,
    ann_cols: list[str] | None = None,
    pseudo: float = 1.0,
) -> pd.DataFrame:
    """Group-vs-group differential: log2FC + Welch t + BH FDR + direction."""
    ann_cols = ann_cols or []
    work = df.copy()
    for c in case_cols + control_cols:
        work[c] = pd.to_numeric(work[c], errors="coerce")
    case = work[case_cols].fillna(0.0).to_numpy(dtype=float)
    ctrl = work[control_cols].fillna(0.0).to_numpy(dtype=float)

    out = pd.DataFrame({id_col: work[id_col].astype(str).values})
    for a in ann_cols:
        out[a] = work[a].values if a in work.columns else np.nan
    out["mean_case"] = case.mean(axis=1)
    out["mean_control"] = ctrl.mean(axis=1)
    out["log2FC"] = np.log2((out["mean_case"] + pseudo) / (out["mean_control"] + pseudo))
    out["pval"] = stats.ttest_ind(case, ctrl, axis=1, equal_var=False).pvalue
    out["fdr"] = bh_fdr(out["pval"].values)
    out["direction"] = np.sign(out["log2FC"]).astype(int)
    return out.sort_values("pval").reset_index(drop=True)


def match_prefix(cols: list[str], prefix: str, require_digit_tail: bool = True) -> list[str]:
    """Select sample columns by prefix, optionally requiring a numeric tail."""
    out = []
    for c in cols:
        if not c.startswith(prefix):
            continue
        if require_digit_tail and not c[len(prefix):].lstrip("_").isdigit():
            continue
        out.append(c)
    return out


def match_regex(cols: list[str], pattern: str) -> list[str]:
    """Select sample columns by a full-match regular expression."""
    return [c for c in cols if re.match(pattern, c)]
