"""Mode: panel direction — extract a focused gene panel's DOR-vs-control log2FC
from a bulk-transcriptome dataset (catalog-driven).

Uses a panel JSON (gene groups) and computes per-gene log2FC + direction.

CLI:
    python -m modes.panel_direction --dataset <id> --id-col gene_id \
        --sym-col gene_name --case "^DOR" --control "^NOR" \
        --panel panels/<name>.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from catalog.catalog import get, resolve  # noqa: E402
from modes import common  # noqa: E402

PANEL_DEFAULT = None  # no biology panel assumed; pass --panel explicitly


def load_panel(path: str) -> dict[str, list[str]]:
    """Accept either {groups: {...}} (legacy) or {name, genes} (module format)."""
    d = json.load(open(os.path.expanduser(path), encoding="utf-8"))
    if "groups" in d:
        return d["groups"]
    if "genes" in d:
        return {d.get("name", "panel"): d["genes"]}
    return d


def run(dataset_id, case, control, id_col="gene_id", sym_col="gene_name",
        panel=PANEL_DEFAULT, filename=None, out_dir=None):
    ds = get(dataset_id)
    filename = filename or ds.get("file") or "gene_fpkm.xls"
    df = pd.read_csv(resolve(ds, filename), sep="\t")
    cols = list(df.columns)
    dcols = common.match_regex(cols, case)
    ccols = common.match_regex(cols, control)
    if not dcols or not ccols:
        raise ValueError(f"{dataset_id}: case={dcols} control={ccols}")

    for c in dcols + ccols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    D = df[dcols].fillna(0.0).to_numpy(float)
    C = df[ccols].fillna(0.0).to_numpy(float)
    out = pd.DataFrame({"id": df[id_col].astype(str).values})
    if sym_col in df.columns:
        out["symbol"] = df[sym_col].astype(str).str.upper().values
    else:
        out["symbol"] = out["id"].str.upper()
    out["mean_case"] = D.mean(axis=1)
    out["mean_control"] = C.mean(axis=1)
    out["log2FC"] = np.log2((out["mean_case"] + 1) / (out["mean_control"] + 1))
    out["pval"] = __import__("scipy.stats", fromlist=["stats"]).ttest_ind(D, C, axis=1, equal_var=False).pvalue
    out["direction"] = np.sign(out["log2FC"]).astype(int)

    panel_groups = load_panel(panel)
    genes = {g.upper() for grp in panel_groups.values() for g in grp}
    sub = out[out["symbol"].isin(genes)].copy()
    for g, members in panel_groups.items():
        sub.loc[sub["symbol"].isin({m.upper() for m in members}), "group"] = g
    sub = sub.sort_values(["group", "log2FC"])

    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/panels")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{dataset_id}_panel.csv")
    sub.to_csv(path, index=False)
    return {"mode": "panel_direction", "dataset": dataset_id, "n_panel_found": len(sub),
            "n_case": len(dcols), "n_control": len(ccols), "out": path}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--id-col", default="gene_id")
    ap.add_argument("--sym-col", default="gene_name")
    ap.add_argument("--case", required=True)
    ap.add_argument("--control", required=True)
    ap.add_argument("--panel", default=PANEL_DEFAULT)
    a = ap.parse_args()
    info = run(a.dataset, a.case, a.control, a.id_col, a.sym_col, a.panel)
    print(info)
    print(pd.read_csv(info["out"]).to_string(index=False))


if __name__ == "__main__":
    main()
