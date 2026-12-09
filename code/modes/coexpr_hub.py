"""Mode: coexpr_hub — WGCNA-style co-expression modules + hub genes (bulk).

Pipeline: top-variable genes -> soft-threshold adjacency (|r|^power) ->
average-linkage modules -> module eigengene (PC1) -> module-trait correlation
(case vs control) -> hub genes by kME (correlation with eigengene).

This operationalizes bulk "upstream" as network hubs (the mainstream approach),
and feeds the evidence-grading layer (not treated as causal).

CLI:
    python -m modes.coexpr_hub --dataset PUB_GSE193136 --id-col gene_id \
        --sym-col gene_name --case "^FPKM.DOR_" --control "^FPKM.NOR_"
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from catalog.catalog import get, resolve  # noqa: E402
from modes.common import match_regex  # noqa: E402


def _load(dataset_id, id_col, sym_col, case, control, filename=None):
    ds = get(dataset_id)
    filename = filename or ds.get("file") or "gene_fpkm.xls"
    df = pd.read_csv(resolve(ds, filename), sep="\t", low_memory=False)
    sym = sym_col if sym_col in df.columns else "gene_name"
    df["_sym"] = df[sym].astype(str).str.upper()
    cols = list(df.columns)
    case_c = match_regex(cols, case)
    ctrl_c = match_regex(cols, control)
    for c in case_c + ctrl_c:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df[df["_sym"].ne("NAN") & df["_sym"].ne("")].groupby("_sym")[case_c + ctrl_c].mean()
    trait = np.array([1] * len(case_c) + [0] * len(ctrl_c))            # 1=DOR, 0=control
    return df, trait, len(case_c), len(ctrl_c)


def run(dataset_id, case, control, id_col="gene_id", sym_col="gene_name",
        top_var=4000, power=6, cut=0.75, min_module=20, top_hub=10, out_dir=None):
    expr, trait, nc, nk = _load(dataset_id, id_col, sym_col, case, control)
    expr = np.log2(expr + 1.0)
    var = expr.var(axis=1)
    expr = expr.loc[var.sort_values(ascending=False).head(top_var).index]
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1).replace(0.0, np.nan), axis=0).dropna()
    if z.shape[0] < min_module:
        return {"mode": "coexpr_hub", "error": "too few genes"}

    corr = np.corrcoef(z.values)
    np.fill_diagonal(corr, 1.0)
    adj = np.abs(corr) ** power
    dist = 1.0 - adj
    np.fill_diagonal(dist, 0.0)
    Z = linkage(squareform(dist, checks=False), method="average")
    labels = fcluster(Z, t=cut, criterion="distance")

    mod_rows, hub_rows = [], []
    for m in sorted(set(labels)):
        genes = z.index[labels == m]
        if len(genes) < min_module:
            continue
        sub = z.loc[genes].values
        centered = sub - sub.mean(axis=1, keepdims=True)
        u, s, vt = np.linalg.svd(centered, full_matrices=False)
        me = vt[0] * s[0]                     # module eigengene (per sample)
        r, p = stats.pearsonr(me, trait)
        kme = np.array([abs(np.corrcoef(sub[i], me)[0, 1]) for i in range(sub.shape[0])])
        order = np.argsort(-kme)[:top_hub]
        mod_rows.append({"module": int(m), "n_genes": len(genes),
                         "trait_r": round(float(r), 3), "trait_p": float(p)})
        for i in order:
            hub_rows.append({"module": int(m), "gene": genes[i], "kME": round(float(kme[i]), 3)})

    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/coexpr")
    os.makedirs(out_dir, exist_ok=True)
    mod_p = os.path.join(out_dir, f"{dataset_id}_modules.csv")
    hub_p = os.path.join(out_dir, f"{dataset_id}_hubs.csv")
    pd.DataFrame(mod_rows).sort_values("trait_p").to_csv(mod_p, index=False)
    pd.DataFrame(hub_rows).to_csv(hub_p, index=False)
    return {"mode": "coexpr_hub", "dataset": dataset_id, "n_genes": int(z.shape[0]),
            "n_modules": len(mod_rows), "out_modules": mod_p, "out_hubs": hub_p}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--id-col", default="gene_id")
    ap.add_argument("--sym-col", default="gene_name")
    ap.add_argument("--case", required=True)
    ap.add_argument("--control", required=True)
    a = ap.parse_args()
    info = run(a.dataset, a.case, a.control, a.id_col, a.sym_col)
    print(info)
    if os.path.exists(info["out_modules"]):
        print(pd.read_csv(info["out_modules"]).head(10).to_string(index=False))
        print(pd.read_csv(info["out_hubs"]).head(12).to_string(index=False))


if __name__ == "__main__":
    main()
