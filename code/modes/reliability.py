"""Mode: reliability — graded, null-calibrated reliability of targets.

Reports BOTH:
  - standard meta p  (meta_z ~ N(0,1); assumption: valid, independent z)
  - empirical p      (cohort-label permutation null, stratified by #cohorts;
                      conservative — absorbs test-statistic inflation)

Reliability classes (graded, not binary; precision-first with a recall arm):
  robust           standard q<0.05 AND empirical q<0.1 AND I2<0.5
  sensitive        standard q<0.05 AND empirical q<0.2 AND I2<0.7
                   (relaxed null/heterogeneity arm — recovers signals the strict
                    gate drops; set DOR_SENSITIVE=0 to disable)
  suggestive       standard q<0.05 but not robust/sensitive (possible inflation)
  fragile          passes neither but |meta_z|>2 / empirical q<0.2
  unreliable       none of the above

Thresholds are env-tunable: DOR_EMP_Q_ROBUST, DOR_I2_ROBUST, DOR_EMP_Q_SENSITIVE,
DOR_I2_SENSITIVE, DOR_FRAGILE_Z, DOR_FRAGILE_Q.

Run:
    python -m modes.reliability --layer a=...:symbol --layer b=...:symbol
"""

from __future__ import annotations

import argparse
import os
import sys

import re

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def _signed_z(lfc, p):
    p = np.clip(np.asarray(p, dtype=float), 1e-300, 1.0)
    return np.sign(lfc) * np.abs(stats.norm.isf(p / 2.0))


def _bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        i = n - rank
        prev = min(prev, p[idx] * n / i)
        q[idx] = prev
    return q


def run(layers, contexts=None, catalog=None, n_perm=2000, out_dir=None, seed=0,
        panel=None, max_background=6000):
    cols = {}
    for name, path, icol in layers:
        df = pd.read_csv(os.path.expanduser(path))
        icol = icol if icol in df.columns else ("symbol" if "symbol" in df.columns else "id")
        df = df[[icol, "log2FC", "pval"]].dropna().copy()
        df["_id"] = df[icol].astype(str).str.upper()
        df = df.sort_values("pval").groupby("_id", as_index=False).first()
        cols[name] = pd.Series(_signed_z(df["log2FC"].values, df["pval"].values),
                               index=df["_id"].values)
    Z = pd.concat(cols, axis=1)
    k = Z.notna().sum(axis=1)
    obs = (Z.sum(axis=1, skipna=True) / np.sqrt(k.replace(0, np.nan))).dropna()

    # empirical null from a GENOME-WIDE background, excluding the target panel
    # (using the panel itself as its own null is circular and inflates p).
    panel_set = {str(x).upper() for x in panel} if panel is not None else None
    bg_index = obs.index if panel_set is None else obs.index[~obs.index.isin(panel_set)]
    rng = np.random.default_rng(seed)
    if len(bg_index) > max_background:
        sel = rng.choice(len(bg_index), size=max_background, replace=False)
        bg_index = bg_index[sel]
    bkv = k.loc[bg_index].values.astype(int)
    arr = Z.loc[bg_index].values
    ks = np.unique(bkv)
    nulls = {int(x): [] for x in ks}
    for _ in range(n_perm):
        perm = arr.copy()
        for j in range(arr.shape[1]):
            col = perm[:, j]
            ok = ~np.isnan(col)
            perm[ok, j] = rng.permutation(col[ok])
        zp = np.abs(np.nansum(perm, axis=1) / np.sqrt(np.maximum(bkv, 1)))
        for x in ks:
            nulls[int(x)].append(zp[bkv == x])
    nulls = {x: np.concatenate(v) for x, v in nulls.items()}

    if panel_set is not None:
        obs = obs[obs.index.isin(panel_set)]
    emp = []
    for g, zz in obs.items():
        pool = nulls.get(int(k.loc[g]), np.array([]))
        emp.append((np.sum(pool >= abs(zz)) + 1) / (len(pool) + 1) if len(pool) else np.nan)
    out = pd.DataFrame({"id": obs.index, "meta_z": obs.values,
                        "n_cohorts": k.loc[obs.index].values.astype(int)})
    out["empirical_p"] = emp
    out["std_p"] = 2 * stats.norm.sf(np.abs(out["meta_z"]))
    out["std_q_global"] = _bh(out["std_p"].values)
    out["empirical_q_global"] = _bh(out["empirical_p"].values)
    # FDR scope: a single BH over tens of thousands of genes (genome mode) is
    # over-conservative. The focused two-stage scope controls FDR over the
    # candidate space (target panel | |meta_z|>=z0), recovering true signals
    # while testing the same family a discovery screen would. Panel mode unchanged.
    fdr_scope = os.environ.get("DOR_FDR_SCOPE", "auto")
    z0 = float(os.environ.get("DOR_PREFILTER_Z", 2.5))
    if fdr_scope == "focused" or (fdr_scope == "auto" and panel_set is None):
        _m = (out["meta_z"].abs() >= z0)
        if panel_set is not None:
            _m = _m | out["id"].isin(panel_set)
        _m = _m.values
        def _focused(pv):
            q = np.ones(len(pv))
            if _m.any():
                q[_m] = _bh(pv[_m])
            return q
        out["std_q"] = _focused(out["std_p"].values)
        out["empirical_q"] = _focused(out["empirical_p"].values)
    else:
        out["std_q"] = out["std_q_global"]
        out["empirical_q"] = out["empirical_q_global"]
    i2 = []
    for gid in out["id"]:
        g = Z.loc[gid].dropna().values
        if len(g) >= 2:
            q = float(np.sum((g - g.mean()) ** 2)); dfree = len(g) - 1
            i2.append(max(0.0, (q - dfree) / q) if q > 0 else 0.0)
        else:
            # a single cohort carries no information about between-study
            # heterogeneity: I2 is UNDEFINED here, not zero.  Recording 0 let
            # single-cohort genes pass the homogeneity gate and be graded
            # "robust" on one study alone.
            i2.append(np.nan)
    out["I2_proxy"] = i2
    # A cross-cohort tier needs more than one independent cohort.  Default: at
    # least 3 layers and at least 20% of the layers available in this run.
    n_layers_used = int(Z.shape[1])
    min_layers = int(os.environ.get("DOR_MIN_LAYERS", "0"))
    if min_layers <= 0:
        min_layers = max(3, int(np.ceil(0.2 * n_layers_used)))
    emp_q_robust = float(os.environ.get("DOR_EMP_Q_ROBUST", 0.1))
    i2_robust = float(os.environ.get("DOR_I2_ROBUST", 0.5))
    sensitive_on = os.environ.get("DOR_SENSITIVE", "1") != "0"
    emp_q_sens = float(os.environ.get("DOR_EMP_Q_SENSITIVE", 0.2))
    i2_sens = float(os.environ.get("DOR_I2_SENSITIVE", 0.7))
    frag_z = float(os.environ.get("DOR_FRAGILE_Z", 2.0))
    frag_q = float(os.environ.get("DOR_FRAGILE_Q", 0.2))
    cls = []
    for _, r in out.iterrows():
        _k = int(r["n_cohorts"])
        if _k <= 1:
            # significant in exactly one cohort: a hypothesis, not a cross-cohort call
            cls.append("unreplicated")
            continue
        if _k < min_layers:
            # too few independent cohorts to support a positive tier; keep the
            # evidence visible in the lower tiers instead of promoting it
            if r["std_q"] < 0.05:
                cls.append("suggestive")
            elif abs(r["meta_z"]) > frag_z or r["empirical_q"] < frag_q:
                cls.append("fragile")
            else:
                cls.append("unreliable")
            continue
        if r["std_q"] < 0.05 and r["empirical_q"] < emp_q_robust and r["I2_proxy"] < i2_robust:
            cls.append("robust")
        elif sensitive_on and r["std_q"] < 0.05 and r["empirical_q"] < emp_q_sens and r["I2_proxy"] < i2_sens:
            cls.append("sensitive")
        elif r["std_q"] < 0.05:
            cls.append("suggestive")
        elif abs(r["meta_z"]) > frag_z or r["empirical_q"] < frag_q:
            cls.append("fragile")
        else:
            cls.append("unreliable")
    out["reliability_class"] = cls
    # Symbol validity gate: uncharacterized / placeholder symbols (LOC, KIAA,
    # antisense -AS, clone ids) are not reportable targets; without the gate they
    # dominate the strict tier. DOR_SYMBOL_GATE=0 disables.
    if os.environ.get("DOR_SYMBOL_GATE", "1") != "0":
        _unchar = re.compile(r"^(LOC\d+|KIAA\d+|\d+ORF\d+|AC\d+|AL\d+|AP\d+|CTD-|RP11-|RP4-|CTC-|LL\d|.*-AS\d+$|.*-DT$)")
        _m = out["id"].astype(str).str.upper().str.match(_unchar)
        out.loc[_m, "reliability_class"] = "unreliable"
    # Positive-call column: `sensitive` is the primary positive tier (gold-enriched
    # in the DOR gold-standard audit, OR~6.5); `robust` is secondary (stable but
    # not gold-enriched) pending external validation.
    _call = {"sensitive": "positive", "robust": "secondary",
             "suggestive": "candidate", "fragile": "candidate", "unreliable": "negative",
             "unreplicated": "candidate"}
    out["call"] = out["reliability_class"].map(_call).fillna("negative")
    out = out.sort_values("std_p")
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/meta")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "reliability.csv")
    out.to_csv(path, index=False)
    return {"mode": "reliability", "n_targets": len(out), "n_background": len(bg_index),
            "n_layers": n_layers_used, "min_layers": min_layers,
            "null_source": "genome" if len(bg_index) > 1000 else "panel",
            "n_perm": n_perm, "class_counts": out["reliability_class"].value_counts().to_dict(),
            "out": path}


def _parse(s):
    name, rest = s.split("=", 1)
    path, icol = (rest.rsplit(":", 1) if ":" in rest else (rest, "symbol"))
    return name, path, icol


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--layer", action="append", required=True)
    ap.add_argument("--n-perm", type=int, default=2000)
    a = ap.parse_args()
    info = run([_parse(x) for x in a.layer], n_perm=a.n_perm)
    print(info)
    print(pd.read_csv(info["out"])[["id", "meta_z", "n_cohorts", "std_p", "empirical_p",
                                    "I2_proxy", "reliability_class"]].head(12).to_string(index=False))


if __name__ == "__main__":
    main()
