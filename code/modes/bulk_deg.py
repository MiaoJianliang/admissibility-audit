"""Mode: bulk transcriptome differential expression (group vs group).

Reads a catalog bulk-transcriptome dataset, computes per-feature log2FC,
Welch t-test, BH FDR and direction.

CLI:
    python -m modes.bulk_deg --dataset GSE003_vcd_mouse \
        --id-col gene_id --case VCD_ --control V_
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


def run(dataset_id, case, control, id_col="gene_id",
        ann_cols=None, out_dir=None, pseudo=1.0, filename=None):
    ds = get(dataset_id)
    filename = filename or ds.get("file") or "gene_fpkm.xls"
    df = pd.read_csv(resolve(ds, filename), sep="\t")
    cols = list(df.columns)
    case_cols = common.match_regex(cols, case)
    ctrl_cols = common.match_regex(cols, control)
    if not case_cols or not ctrl_cols:
        raise ValueError(f"{dataset_id}: matched case={case_cols} control={ctrl_cols}")

    sfx = "gene_name" if "gene_name" in cols else None
    if sfx and sfx not in (ann_cols or []):
        ann_cols = (ann_cols or []) + [sfx]

    res = common.differential(df, case_cols, ctrl_cols, id_col, ann_cols, pseudo)
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"{dataset_id}_deg.csv")
    res.to_csv(out, index=False)
    return {"mode": "bulk_deg", "dataset": dataset_id,
            "n_case": len(case_cols), "n_control": len(ctrl_cols),
            "n_features": len(res), "out": out}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--id-col", default="gene_id")
    ap.add_argument("--case", required=True)
    ap.add_argument("--control", required=True)
    a = ap.parse_args()
    info = run(a.dataset, a.case, a.control, a.id_col)
    print(info)
    df = pd.read_csv(info["out"])
    print(df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
