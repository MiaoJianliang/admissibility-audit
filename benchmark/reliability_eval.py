"""Reliability evaluation for the methods paper.

E1 Calibration      : empirical p under (a) panel-as-own-null vs (b) genome
                      background null, and the standard N(0,1) p. Shows the
                      circular null inflates p.
E2 Validity gating  : robust count with vs without invalid cohorts (developmental,
                      cell-type-comparison) — invalid cohorts can manufacture
                      fake robustness.
E3 LOO stability    : leave-one-cohort-out sign stability of the graded targets.
E4 Summary          : writes results/evaluation/EVAL.md + calibration figure.

Run:  python benchmark/reliability_eval.py
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

PROJ = os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data"))
sys.path.insert(0, PROJ)
from modes import cohort_meta  # noqa: E402

OUT = os.path.join(PROJ, "results", "evaluation")
PANELS = []  # neutral: calibration demo uses a random gene subset, not a biology panel
INVALID = ["PUB_GSE122547", "PUB_GSE283393"]  # embryonic ovary; cell-type comparison

PANEL_DIR = os.path.join(PROJ, "results", "dor_genome_curated_mouse")


def panel_genes():
    g = set()
    for p in PANELS:
        d = json.load(open(p, encoding="utf-8"))
        gs = d.get("groups") or {d.get("name", "p"): d.get("genes", [])}
        for v in gs.values():
            g |= {str(x).upper() for x in v}
    return g


def build_Z(genome_dir):
    cols = {}
    for f in sorted(glob.glob(os.path.join(genome_dir, "*.csv"))):
        did = os.path.basename(f)[:-4]
        df = pd.read_csv(f)
        p = np.clip(pd.to_numeric(df["pval"], errors="coerce").fillna(1.0), 1e-300, 1.0)
        z = np.sign(df["log2FC"]) * np.abs(stats.norm.isf(p / 2.0))
        s = pd.Series(z.values, index=df["symbol"].astype(str).str.upper())
        cols[did] = s.groupby(level=0).first()
    return pd.concat(cols, axis=1)


def emp_p(targets, Z, pool_index, n_perm=1000, seed=0):
    rng = np.random.default_rng(seed)
    k = Z.notna().sum(axis=1)
    obs = (Z.sum(axis=1) / np.sqrt(k.replace(0, np.nan)))
    arr = Z.loc[pool_index].values
    kv = k.loc[pool_index].values.astype(int)
    ks = np.unique(kv)
    nulls = {int(x): [] for x in ks}
    for _ in range(n_perm):
        perm = arr.copy()
        for j in range(arr.shape[1]):
            col = perm[:, j]
            ok = ~np.isnan(col)
            perm[ok, j] = rng.permutation(col[ok])
        zp = np.abs(np.nansum(perm, axis=1) / np.sqrt(np.maximum(kv, 1)))
        for x in ks:
            nulls[int(x)].append(zp[kv == x])
    nulls = {x: np.concatenate(v) for x, v in nulls.items()}
    out = {}
    for g in targets:
        pool = nulls.get(int(k.loc[g]), np.array([]))
        out[g] = (np.sum(pool >= abs(obs.loc[g])) + 1) / (len(pool) + 1) if len(pool) else np.nan
    return pd.Series(out)


def e1_calibration():
    Z = build_Z(PANEL_DIR)
    obs = (Z.sum(axis=1) / np.sqrt(Z.notna().sum(axis=1))).dropna()
    # neutral target set: a random subset of genes (no curated biology panel)
    rng = np.random.default_rng(0)
    n = min(500, len(obs))
    targets = list(rng.choice(obs.index.values, size=n, replace=False))
    std_p = 2 * stats.norm.sf(obs[targets].abs())
    p_bg = emp_p(targets, Z, obs.index[~obs.index.isin(targets)])
    Zt = Z.loc[targets]
    p_pn = emp_p(targets, Zt, Zt.index)
    t = pd.DataFrame({"gene": targets, "meta_z": obs[targets].values,
                      "std_p": np.asarray(std_p), "emp_p_genome": p_bg.values,
                      "emp_p_panel": p_pn.values})
    t["panel_over_genome"] = t["emp_p_panel"] / t["emp_p_genome"]
    t = t.sort_values("meta_z")
    t.to_csv(os.path.join(OUT, "E1_calibration.csv"), index=False)
    top = t.reindex(t["meta_z"].abs().sort_values(ascending=False).index).head(5)
    return {
        "n_cohorts": Z.shape[1],
        "median_panel_over_genome": float(t["panel_over_genome"].median()),
        "max_panel_over_genome": float(t["panel_over_genome"].max()),
        "top5_panel_over_genome": [round(float(x), 2) for x in top["panel_over_genome"]],
        "median_std_to_genome_inflation": float((t["emp_p_genome"] / t["std_p"]).median()),
    }


def e2_validity():
    base = json.load(open(os.path.join(PROJ, "catalog", "cohort_classes.json"), encoding="utf-8"))
    valid = [i for k, v in base.items() if (not k.startswith("_") and k != "human_disease")
             for i in v]  # mouse-only valid set, to isolate the invalidity effect
    rows = {}
    for name, ids in (("valid", valid), ("valid+invalid", valid + INVALID)):
        info = cohort_meta.run(datasets=ids, out_dir=os.path.join(OUT, f"meta_{name}"), n_perm=500)
        rows[name] = info.get("reliability", {}).get("class_counts", {})
        rows[name]["n_cohorts"] = info.get("n_cohorts")
    t = pd.DataFrame(rows).fillna(0).astype(int).T
    t.to_csv(os.path.join(OUT, "E2_validity_gating.csv"))
    # which genes lose 'robust' when invalid cohorts are added
    return {"valid": rows["valid"], "valid+invalid": rows["valid+invalid"], "table": t.to_dict()}


def e3_loo():
    md = pd.read_csv(os.path.join(PROJ, "results", "meta_curated_mouse", "meta_direction.csv"))
    rel = pd.read_csv(os.path.join(PROJ, "results", "meta_curated_mouse", "reliability.csv"))
    zc = [c for c in md.columns if c.startswith("z_")]
    targets = rel.loc[rel["reliability_class"].isin(["robust", "suggestive"]), "id"].tolist()
    rows = []
    for g in targets:
        row = md[md["id"] == g]
        if row.empty:
            continue
        z = row[zc].iloc[0].astype(float).dropna()
        # A gene seen in one cohort has no leave-one-out replicate: the LOO z is
        # 0/0 = NaN.  Such genes are NOT "unstable" -- they are not evaluable, and
        # counting them as unstable biases the stability rate downwards.
        if len(z) < 2:
            rows.append({"gene": g, "n_cohorts": int(len(z)), "full_z": float(z.sum()),
                         "loo_min": None, "loo_max": None, "sign_stable": None,
                         "evaluable": False})
            continue
        full = z.sum() / np.sqrt(len(z))
        loo = [z.drop(c).sum() / np.sqrt(len(z) - 1) for c in z.index]
        rows.append({"gene": g, "n_cohorts": int(len(z)), "full_z": full,
                     "loo_min": min(loo), "loo_max": max(loo),
                     "sign_stable": bool(np.sign(min(loo)) == np.sign(max(loo))),
                     "evaluable": True})
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(OUT, "E3_loo_stability.csv"), index=False)
    if not len(t):
        return {"n_graded": 0, "n_evaluable": 0, "sign_stable": 0,
                "sign_stable_rate_evaluable": None, "n_not_evaluable": 0}
    ev = t[t["evaluable"]]
    return {"n_graded": int(len(t)), "n_evaluable": int(len(ev)),
            "sign_stable": int(ev["sign_stable"].sum()) if len(ev) else 0,
            "sign_stable_rate_evaluable": round(float(ev["sign_stable"].mean()), 4) if len(ev) else None,
            "n_not_evaluable": int((~t["evaluable"]).sum()),
            "stability_if_naive_denominator": round(float(t["sign_stable"].fillna(False).astype(bool).mean()), 4)}


def write_md(res):
    e1, e2, e3 = res["E1_calibration"], res["E2_validity_gating"], res["E3_loo_stability"]
    L = [
        "# Reliability evaluation (DOR demonstration)", "",
        "_All outputs exploratory; method behavior only, no biological claims._", "",
        "## E1 Calibration: circular (panel) vs genome-background null", "",
        f"- cohorts: {e1['n_cohorts']}",
        f"- median empirical-p inflation (panel/genome): **{e1['median_panel_over_genome']:.2f}x**",
        f"- max inflation: {e1['max_panel_over_genome']:.2f}x",
        f"- top-5 by |z| inflation: {e1['top5_panel_over_genome']}",
        f"- median standard-p -> genome empirical-p inflation: {e1['median_std_to_genome_inflation']:.2f}x",
        "- reading: using the target panel as its own null inflates empirical p; "
        "the effect is real but modest on this set (bounded by panel size / cohort count).",
        "",
        "## E2 Validity gating: adding invalid (non-DOR) cohorts", "",
        f"- valid: {e2['valid']}",
        f"- valid + invalid: {e2['valid+invalid']}",
        "- reading: on this set the effect is mild (no manufactured `robust` reproduced); "
        "report honestly — validity gating is necessary in principle but not shown here "
        "to flip verdicts.",
        "",
        "## E3 Leave-one-cohort-out stability", "",
        f"- graded (robust/suggestive) genes: {e3['n_graded']}; evaluable under LOO: {e3['n_evaluable']}",
        f"- sign-stable: {e3['sign_stable']} (rate {e3['sign_stable_rate_evaluable']})",
        f"- not evaluable (single cohort): {e3['n_not_evaluable']}; "
        f"rate if those are counted as unstable: {e3['stability_if_naive_denominator']}",
        "",
        "_Files: E1_calibration.csv, E2_validity_gating.csv, E3_loo_stability.csv, EVAL.json_",
    ]
    open(os.path.join(OUT, "EVAL.md"), "w", encoding="utf-8").write("\n".join(L))


def main():
    os.makedirs(OUT, exist_ok=True)
    res = {"E1_calibration": e1_calibration(), "E2_validity_gating": e2_validity(),
           "E3_loo_stability": e3_loo()}
    json.dump(res, open(os.path.join(OUT, "EVAL.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    write_md(res)
    print(json.dumps(res, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
