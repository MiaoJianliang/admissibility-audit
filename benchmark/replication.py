"""Benchmark: real-data cross-cohort replication (LOO).

For each held-out cohort, discover targets on the others (meta_conflict ->
consistent / context_specific) and test whether their DIRECTION replicates in
the held-out cohort. Compare framework-selected targets vs all-targets baseline.

Run:  python benchmark/replication.py
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from modes import meta_conflict  # noqa: E402

OUT = os.path.join(ROOT, "results", "benchmark")

COHORTS = [
    ("GSE193136", os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/panels/PUB_GSE193136_panel.csv"), "symbol"),
    ("GSE288033", os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/panels/PUB_GSE288033_panel.csv"), "symbol"),
]


def _dir(path, icol):
    df = pd.read_csv(path)
    icol = icol if icol in df.columns else ("symbol" if "symbol" in df.columns else "id")
    df["_id"] = df[icol].astype(str).str.upper()
    df = df.sort_values("pval").groupby("_id", as_index=False).first()
    return dict(zip(df["_id"], np.sign(df["log2FC"])))


def main() -> None:
    dirs = {name: _dir(path, icol) for name, path, icol in COHORTS}
    results = {}
    for held, _, _ in COHORTS:
        disc = [(n, p, i) for n, p, i in COHORTS if n != held]
        if not disc:
            continue
        info = meta_conflict.run(disc, out_dir=OUT)
        sel = pd.read_csv(info["out"])
        sel_genes = set(sel[sel["resolution"].isin(["consistent", "context_specific"])]["id"])
        vd = dirs[held]
        rel = [g for g in sel_genes if g in vd]
        rep = np.mean([vd[g] == sel.set_index("id").loc[g, "resolved_direction"] for g in rel]) if rel else float("nan")
        # baseline: all genes shared
        shared = [g for g in sel["id"] if g in vd]
        base_rep = np.mean([vd[g] == sel.set_index("id").loc[g, "resolved_direction"] for g in shared]) if shared else float("nan")
        results[held] = {"n_selected": len(sel_genes), "n_replicated": len(rel),
                         "replication_rate": None if np.isnan(rep) else round(float(rep), 3),
                         "baseline_all_genes_rate": None if np.isnan(base_rep) else round(float(base_rep), 3)}
    json.dump(results, open(os.path.join(OUT, "replication_summary.json"), "w"), indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
