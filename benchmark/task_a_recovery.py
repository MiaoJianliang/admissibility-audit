"""Task A: known-gene recovery on REAL DOR cohorts.

Ranks all genes by transcriptome evidence (DOR vs control) and measures how well
curated known POI/DOR genes are recovered (recall@K, enrichment vs random),
comparing a single cohort vs cross-cohort meta.

Run:  python benchmark/task_a_recovery.py
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from modes import bulk_deg  # noqa: E402

OUT = os.path.join(ROOT, "results", "benchmark")

COHORTS = {
    "GSE193136_granulosa": dict(dataset_id="PUB_GSE193136", id_col="gene_id",
                                case="^FPKM.DOR_", control="^FPKM.NOR_"),
    "GSE288033_blood": dict(dataset_id="PUB_GSE288033", id_col="gene_id",
                            case="^POI_[0-9]+", control="^CT_[0-9]+"),
}


def zscore(df):
    p = df["pval"].clip(1e-300, 1.0)
    return np.sign(df["log2FC"]) * np.abs(stats.norm.isf(p.values / 2.0))


def recall_at(ranked_symbols, known, K):
    top = set(ranked_symbols[:K])
    return len(top & known) / len(known)


def auc_enrichment(ranked_symbols, known):
    """Prob a known gene ranks above a random gene (0.5 = no enrichment)."""
    pos = {g: i for i, g in enumerate(ranked_symbols)}
    n = len(ranked_symbols)
    ranks = [pos[g] for g in known if g in pos]
    if not ranks or n < 2:
        return None
    return float(np.mean([1 - r / (n - 1) for r in ranks]))


def known_ranks(ranked_symbols, known):
    pos = {g: i for i, g in enumerate(ranked_symbols)}
    rows = [(g, pos[g]) for g in known if g in pos]
    rows.sort(key=lambda x: x[1])
    return rows[:12]


def main() -> None:
    known = {g.upper() for g in json.load(open(os.path.join(ROOT, "benchmark/known_genes.json")))["genes"]}
    per_z = {}
    for name, cfg in COHORTS.items():
        info = bulk_deg.run(cfg["dataset_id"], cfg["case"], cfg["control"], cfg["id_col"])
        df = pd.read_csv(info["out"])
        df["symbol"] = df["gene_name"].astype(str).str.upper()
        s = pd.Series(zscore(df), index=df["symbol"].values)
        s = s[~s.index.isin(["NAN", ""])].groupby(level=0).max()
        per_z[name] = s

    meta = pd.concat(per_z.values(), axis=1)
    meta_z = meta.sum(axis=1, skipna=True) / np.sqrt(meta.notna().sum(axis=1).replace(0, np.nan))

    results = {}
    for name, z in per_z.items():
        ranked = list(z.reindex(z.abs().sort_values(ascending=False).index).index)
        results[name] = {f"recall@{K}": round(recall_at(ranked, known, K), 3)
                         for K in (50, 100, 200, 500)}
        results[name]["n_genes"] = int(len(ranked))
    rz = list(meta_z.reindex(meta_z.abs().sort_values(ascending=False).index).index)
    results["META"] = {f"recall@{K}": round(recall_at(rz, known, K), 3)
                       for K in (50, 100, 200, 500)}
    results["META"]["n_genes"] = int(len(rz))
    results["META"]["auc_enrichment"] = round(auc_enrichment(rz, known) or 0.0, 3)
    results["META"]["top_known_ranks"] = known_ranks(rz, known)
    for name, z in per_z.items():
        ranked = list(z.reindex(z.abs().sort_values(ascending=False).index).index)
        results[name]["auc_enrichment"] = round(auc_enrichment(ranked, known) or 0.0, 3)
    # random expectation
    n = len(rz)
    results["random_expectation"] = {f"recall@{K}": round(min(1.0, K / n * len(known) / len(known)), 3)
                                     for K in (50, 100, 200, 500)}
    results["random_expectation"] = {f"recall@{K}": round(K / n, 3) for K in (50, 100, 200, 500)}

    os.makedirs(OUT, exist_ok=True)
    json.dump(results, open(os.path.join(OUT, "task_a_recovery.json"), "w"), indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
