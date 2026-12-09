"""Mode: ml_screen — machine-learning feature selection for key/upstream genes.

Three selectors on case-vs-control expression, then a consensus (>=2 methods):
  - LASSO (L1 logistic)   -> non-zero coefficients
  - RandomForest          -> Gini importance (top-k)
  - SVM-RFE (linear SVM)  -> recursive feature elimination (top-k)

The ROC AUC is computed with **nested CV**: feature selection is redone inside
each CV fold, so the estimate is not inflated by selection leakage.

CLI:
    python -m modes.ml_screen --dataset PUB_GSE288033 --id-col gene_id \
        --sym-col gene_name --case "^POI_[0-9]+" --control "^CT_[0-9]+"
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import RFE
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC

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
    X = df.groupby("_sym")[case_c + ctrl_c].mean()
    X = X[X.index.str.len() > 0]
    y = np.array([1] * len(case_c) + [0] * len(ctrl_c))
    return X, y


def _select(M, y, genes, top_k):
    lasso = LogisticRegression(penalty="l1", solver="liblinear", C=0.1, max_iter=2000).fit(M, y)
    lg = set(genes[np.abs(lasso.coef_[0]) > 0])
    rf = RandomForestClassifier(n_estimators=300, random_state=0).fit(M, y)
    rg = set(genes[np.argsort(-rf.feature_importances_)[:top_k]])
    rfe = RFE(LinearSVC(C=0.1, max_iter=5000), n_features_to_select=top_k).fit(M, y)
    sg = set(genes[rfe.support_])
    cnt = Counter(list(lg) + list(rg) + list(sg))
    consensus = [g for g, c in cnt.items() if c >= 2]
    return lg, rg, sg, consensus


def run(dataset_id, case, control, id_col="gene_id", sym_col="gene_name",
        top_var=2000, top_k=50, n_splits=5, out_dir=None):
    X, y = _load(dataset_id, id_col, sym_col, case, control)
    X = np.log2(X + 1.0)
    var = X.var(axis=1)
    X = X.loc[var.sort_values(ascending=False).head(top_var).index]
    genes = np.array(X.index)
    gidx = {g: i for i, g in enumerate(genes)}
    M = StandardScaler().fit_transform(X.values.T)

    lg, rg, sg, consensus = _select(M, y, genes, top_k)

    # nested CV AUC (selection inside each fold)
    ytrue, yscores = [], []
    for tr, te in StratifiedKFold(n_splits, shuffle=True, random_state=0).split(M, y):
        _, _, _, cons = _select(M[tr], y[tr], genes, top_k)
        idx = [gidx[g] for g in cons if g in gidx]
        if len(idx) < 2 or len(set(y[tr])) < 2:
            continue
        clf = LogisticRegression(max_iter=2000).fit(M[tr][:, idx], y[tr])
        yscores.extend(clf.predict_proba(M[te][:, idx])[:, 1])
        ytrue.extend(y[te])
    auc = roc_auc_score(ytrue, yscores) if len(set(ytrue)) > 1 else float("nan")

    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/ml")
    os.makedirs(out_dir, exist_ok=True)
    rows = [{"gene": g, "lasso": g in lg, "rf": g in rg, "svm_rfe": g in sg,
             "n_methods": int(g in lg) + int(g in rg) + int(g in sg)} for g in genes]
    out = pd.DataFrame(rows).sort_values("n_methods", ascending=False)
    path = os.path.join(out_dir, f"{dataset_id}_ml_screen.csv")
    out.to_csv(path, index=False)
    return {"mode": "ml_screen", "dataset": dataset_id, "n_genes": len(genes),
            "lasso": len(lg), "rf": len(rg), "svm_rfe": len(sg),
            "consensus": len(consensus), "consensus_genes": consensus[:20],
            "nested_cv_auc": None if np.isnan(auc) else round(float(auc), 3), "out": path}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--id-col", default="gene_id")
    ap.add_argument("--sym-col", default="gene_name")
    ap.add_argument("--case", required=True)
    ap.add_argument("--control", required=True)
    a = ap.parse_args()
    print(run(a.dataset, a.case, a.control, a.id_col, a.sym_col))


if __name__ == "__main__":
    main()
