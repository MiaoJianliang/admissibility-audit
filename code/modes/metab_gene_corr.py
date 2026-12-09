"""Mode: metab_gene_corr — L2 metabolite-gene correlation.

Correlates per-sample metabolite intensities with per-sample gene expression
(requires PAIRED samples: the same cohort measured by both omics). If the two
inputs share no sample columns, reports status "missing" (never fabricates).

For a paired transcriptome + metabolome table, provide both CSVs with a common
set of sample columns (rows = features).

CLI (simulate, for testing):
    python -m modes.metab_gene_corr --simulate
CLI (real):
    python -m modes.metab_gene_corr --genes genes.csv --metabs metabs.csv \
        --id-genes gene_name --id-metabs Name --sample-regex "^all_" [--samples s1,s2]
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def _pfdr(p):
    p = np.asarray(p, float)
    order = np.argsort(p); n = len(p); q = np.empty(n); prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        i = n - rank
        prev = min(prev, p[idx] * n / i)
        q[idx] = prev
    return q


def run(genes_csv=None, metabs_csv=None, id_genes="gene_name", id_metabs="Name",
        sample_regex=None, samples=None, min_abs_r=0.5, simulate=False, out_dir=None):
    if simulate:
        rng = np.random.default_rng(0)
        ns = 30
        m = pd.DataFrame(rng.normal(0, 1, (20, ns)), columns=[f"S{i}" for i in range(ns)],
                         index=[f"met{i}" for i in range(20)])
        # 3 genes correlated to 3 metabolites, rest random
        g = pd.DataFrame(rng.normal(0, 1, (15, ns)), columns=m.columns,
                         index=[f"gene{i}" for i in range(15)])
        for i in range(3):
            g.iloc[i] = m.iloc[i].values + rng.normal(0, 0.3, ns)
        g.index = [f"gene{i}" for i in range(15)]
        return _corr(g, m, id_genes="idx", id_metabs="idx", min_abs_r=min_abs_r, out_dir=out_dir)

    g = pd.read_csv(os.path.expanduser(genes_csv))
    m = pd.read_csv(os.path.expanduser(metabs_csv))
    gc = id_genes if id_genes in g.columns else ("symbol" if "symbol" in g.columns else "id")
    mc = id_metabs if id_metabs in m.columns else "Name"
    gs = [c for c in g.columns if c != gc and (sample_regex is None or pd.Series([c]).str.match(sample_regex).iloc[0])]
    ms = [c for c in m.columns if c != mc and (sample_regex is None or pd.Series([c]).str.match(sample_regex).iloc[0])]
    shared = [c for c in gs if c in ms]
    if not shared:
        return {"mode": "metab_gene_corr", "status": "missing",
                "message": "no shared sample columns (paired data required)"}
    gi = g.set_index(gc)[shared]
    mi = m.set_index(mc)[shared]
    return _corr(gi, mi, id_genes="idx", id_metabs="idx", min_abs_r=min_abs_r, out_dir=out_dir)


def _corr(g, m, id_genes, id_metabs, min_abs_r, out_dir):
    rows = []
    for gene in g.index:
        gv = pd.to_numeric(g.loc[gene], errors="coerce").values.astype(float)
        for met in m.index:
            mv = pd.to_numeric(m.loc[met], errors="coerce").values.astype(float)
            ok = ~(np.isnan(gv) | np.isnan(mv))
            if ok.sum() < 5:
                continue
            r, p = stats.pearsonr(gv[ok], mv[ok])
            if abs(r) >= min_abs_r:
                rows.append({"gene": gene, "metabolite": met, "r": round(float(r), 3), "pval": float(p)})
    out = pd.DataFrame(rows)
    if len(out):
        out["fdr"] = _pfdr(out["pval"].values)
        out = out.sort_values("pval")
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/metab_gene")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "metab_gene_corr.csv")
    out.to_csv(path, index=False)
    return {"mode": "metab_gene_corr", "n_pairs": len(out), "out": path}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--genes"); ap.add_argument("--metabs")
    ap.add_argument("--id-genes", default="gene_name"); ap.add_argument("--id-metabs", default="Name")
    ap.add_argument("--sample-regex", default=None)
    a = ap.parse_args()
    print(run(a.genes, a.metabs, a.id_genes, a.id_metabs, a.sample_regex, simulate=a.simulate))


if __name__ == "__main__":
    main()
