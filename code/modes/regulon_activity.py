"""Mode: regulon_activity — TF activity inference (DoRothEA/VIPER-lite).

For each TF in a regulon (TF -> target genes), the TF activity per sample is the
mean z-scored expression of its targets (a decoupleR/VIPER-style proxy). TF
activity is then compared between case and control.

Regulon source: a TF->target map (default panels/tf_targets_lipid.json); swap in
DoRothEA for a genome-wide regulon set.

CLI:
    python -m modes.regulon_activity --dataset PUB_GSE193136 --id-col gene_id \
        --sym-col gene_name --case "^FPKM.DOR_" --control "^FPKM.NOR_"
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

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
    return X, case_c, ctrl_c


def run(dataset_id, case, control, id_col="gene_id", sym_col="gene_name",
        regulon=None, out_dir=None):
    regulon = regulon or os.path.join(ROOT, "panels", "tf_targets_lipid.json")
    links = json.load(open(regulon, encoding="utf-8"))["links"]
    X, case_c, ctrl_c = _load(dataset_id, id_col, sym_col, case, control)
    X = np.log2(X + 1.0)
    z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1).replace(0.0, np.nan), axis=0)

    rows = []
    for tf, targets in links.items():
        tg = [t.upper() for t in targets if t.upper() in z.index]
        if len(tg) < 3:
            continue
        act = z.loc[tg].mean(axis=0)                 # activity per sample
        a_case = act[case_c].values
        a_ctrl = act[ctrl_c].values
        t, p = stats.ttest_ind(a_case, a_ctrl, equal_var=False)
        rows.append({"tf": tf, "n_targets": len(tg),
                     "activity_case": round(float(a_case.mean()), 3),
                     "activity_control": round(float(a_ctrl.mean()), 3),
                     "delta": round(float(a_case.mean() - a_ctrl.mean()), 3),
                     "direction": int(np.sign(a_case.mean() - a_ctrl.mean())), "pval": float(p)})
    out = pd.DataFrame(rows).sort_values("pval")
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/regulon")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{dataset_id}_tf_activity.csv")
    out.to_csv(path, index=False)
    return {"mode": "regulon_activity", "dataset": dataset_id, "n_tfs": len(out), "out": path}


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
    print(pd.read_csv(info["out"]).to_string(index=False))


if __name__ == "__main__":
    main()
