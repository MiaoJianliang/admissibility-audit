"""Heterogeneity benchmark: where random-effects (RE) beats fixed-effect (FE).

Simulates cohorts with TRUE between-cohort effect heterogeneity (tau^2 > 0) and
measures 95% CI coverage of the true mean effect:
  FE underestimates uncertainty -> undercoverage
  RE accounts for tau^2          -> nominal coverage

Run:  python benchmark/heterogeneity.py
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from benchmark.run_benchmark import OUT  # noqa: E402


def meta(e, se):
    w = 1 / se**2
    mu_fe = np.sum(w * e) / np.sum(w)
    se_fe = np.sqrt(1 / np.sum(w))
    Q = np.sum(w * (e - mu_fe) ** 2)
    df = len(e) - 1
    C = np.sum(w) - np.sum(w**2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    ws = 1 / (se**2 + tau2)
    mu_re = np.sum(ws * e) / np.sum(ws)
    se_re = np.sqrt(1 / np.sum(ws))
    i2 = max(0.0, (Q - df) / Q) if Q > 0 else 0.0
    return (mu_fe, se_fe), (mu_re, se_re), tau2, i2


def main(n_genes=500, k=6, tau2_true=0.04, seed=1):
    rng = np.random.default_rng(seed)
    fe_cov = re_cov = 0
    fe_cover_se = re_cover_se = 0.0
    tau_est = []
    for _ in range(n_genes):
        mu_true = rng.normal(0, 0.3)
        se = rng.uniform(0.05, 0.12, k)
        e = rng.normal(mu_true, np.sqrt(tau2_true), k)
        (mu_fe, se_fe), (mu_re, se_re), tau2, i2 = meta(e, se)
        fe_cov += abs(mu_fe - mu_true) <= 1.96 * se_fe
        re_cov += abs(mu_re - mu_true) <= 1.96 * se_re
        fe_cover_se += se_fe
        re_cover_se += se_re
        tau_est.append(tau2)
    summary = {
        "n_genes": n_genes, "k_cohorts": k, "tau2_true": tau2_true,
        "coverage_95_FE": round(fe_cov / n_genes, 3),
        "coverage_95_RE": round(re_cov / n_genes, 3),
        "mean_se_FE": round(fe_cover_se / n_genes, 4),
        "mean_se_RE": round(re_cover_se / n_genes, 4),
        "mean_tau2_hat": round(float(np.mean(tau_est)), 4),
    }
    os.makedirs(OUT, exist_ok=True)
    json.dump(summary, open(os.path.join(OUT, "heterogeneity_summary.json"), "w"), indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
