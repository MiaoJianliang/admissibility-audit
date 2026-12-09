"""Ablation for the conflict-resolving triangulation (methods paper).

Runs the simulated benchmark under variants that remove one component each:
  full            random-effects meta + conflict taxonomy + within-context check
  -re             fixed-effect meta (no random effects)
  -within-check   context_specific without verifying within-context agreement
  -taxonomy       naive majority-sign (no conflict classes at all)

Run:  python benchmark/ablation.py
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from benchmark.run_benchmark import OUT, simulate  # noqa: E402


def _se(e, p):
    p = np.clip(p, 1e-300, 1.0)
    z = np.abs(stats.norm.isf(p / 2.0))
    return np.abs(e) / np.where(z < 1e-6, np.nan, z)


def _meta(e, se, random=True):
    ok = ~(np.isnan(e) | np.isnan(se) | (se <= 0))
    e, se = e[ok], se[ok]
    if len(e) == 0:
        return np.nan, np.nan, 0.0
    w = 1 / se**2
    mu_fe = np.sum(w * e) / np.sum(w)
    Q = np.sum(w * (e - mu_fe) ** 2)
    df = len(e) - 1
    tau2 = 0.0
    if random and df > 0:
        C = np.sum(w) - np.sum(w**2) / np.sum(w)
        tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    ws = 1 / (se**2 + tau2)
    mu = np.sum(ws * e) / np.sum(ws)
    I2 = max(0.0, (Q - df) / Q) if (Q > 0 and df > 0) else 0.0
    return mu, I2, len(e)


def classify(eff, se, ctx, variant):
    mu, i2, k = _meta(eff, se, random=(variant != "no_re"))
    if np.isnan(mu):
        return "noise"
    direction = np.sign(mu)
    up = int((eff > 0).sum()); down = int((eff < 0).sum())
    conflict = up > 0 and down > 0

    tissues = {c[0] for c in ctx}
    cross = len(tissues) > 1
    # within-context agreement
    grp = {}
    for s, c in zip(np.sign(eff), ctx):
        grp.setdefault(c[0], []).append(s)
    within_ok = all(max(sum(1 for s in v if s > 0), sum(1 for s in v if s < 0)) / len(v) >= 0.8
                    for v in grp.values() if v)
    cross_differs = len({np.sign(sum(v)) for v in grp.values()}) > 1

    if variant == "no_taxonomy":
        return "consistent" if not conflict else "noise"
    if not conflict and i2 < 0.5:
        return "consistent"
    if cross and cross_differs and (within_ok or variant == "no_within_check"):
        return "context_specific"
    if conflict:
        return "noise"
    return "consistent"


def main() -> None:
    paths, ctx, truth = simulate()
    # load per-cohort effects/se into a per-gene table
    frames = []
    for name, path, icol in paths:
        df = pd.read_csv(path)
        df["cohort"] = name
        frames.append(df[["id", "log2FC", "pval", "cohort"]])
    allc = pd.concat(frames)
    allc["se"] = _se(allc["log2FC"].values, allc["pval"].values)

    results = {}
    for variant in ("full", "no_re", "no_within_check", "no_taxonomy"):
        y_true, y_pred = [], []
        for gid, g in allc.groupby("id"):
            lab = classify(g["log2FC"].values, g["se"].values,
                           [ctx[c] for c in g["cohort"]], variant)
            y_true.append(truth[gid]); y_pred.append(lab)
        acc = float(np.mean(np.array(y_true) == np.array(y_pred)))
        per = {}
        for c in ("consistent", "context_specific", "noise"):
            m = np.array(y_true) == c
            per[c] = float((np.array(y_pred)[m] == c).mean()) if m.any() else None
        results[variant] = {"accuracy": acc, "per_class": per}

    json.dump(results, open(os.path.join(OUT, "ablation_summary.json"), "w"), indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
