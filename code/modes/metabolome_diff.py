"""Mode: metabolome differential (group vs group).

Reads a catalog metabolome dataset, computes per-metabolite log2FC, Welch t,
BH FDR and direction. Metabolite annotations (class / HMDB / KEGG) are carried.

CLI:
    python -m modes.metabolome_diff --dataset GSE006_metab_human \
        --id-col Name --case all_D --control all_N
"""

from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from catalog.catalog import get, resolve  # noqa: E402
from modes import common  # noqa: E402

ANN = ["Class I(English)", "HMDB ID", "KEGG ID", "Lipidmaps ID", "Chinese name"]


def run(dataset_id, case, control, id_col="Name",
        out_dir=None, pseudo=1.0):
    ds = get(dataset_id)
    df = pd.read_csv(resolve(ds), sep="\t")
    cols = list(df.columns)
    case_cols = common.match_regex(cols, case)
    ctrl_cols = common.match_regex(cols, control)
    if not case_cols or not ctrl_cols:
        raise ValueError(f"{dataset_id}: matched case={case_cols} control={ctrl_cols}")

    ann = [a for a in ANN if a in cols]
    res = common.differential(df, case_cols, ctrl_cols, id_col, ann, pseudo)
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"{dataset_id}_metab.csv")
    res.to_csv(out, index=False)
    return {"mode": "metabolome_diff", "dataset": dataset_id,
            "n_case": len(case_cols), "n_control": len(ctrl_cols),
            "n_features": len(res), "out": out}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--id-col", default="Name")
    ap.add_argument("--case", required=True)
    ap.add_argument("--control", required=True)
    a = ap.parse_args()
    info = run(a.dataset, a.case, a.control, a.id_col)
    print(info)
    df = pd.read_csv(info["out"])
    print(df.head(12).to_string(index=False))


if __name__ == "__main__":
    main()
