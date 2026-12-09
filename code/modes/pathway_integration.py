"""Mode: pathway_integration — L2 bridging of transcriptome and metabolome.

For each curated pathway, combine:
  - gene evidence  : fraction/direction of the pathway's genes changed in DEG
  - metabolite evidence : fraction/direction of the pathway's metabolites changed
  - consistency    : sign alignment between gene and metabolite evidence
and test enrichment (hypergeometric) on both sides.

Metabolite matching is case-insensitive keyword match on the metabolite name.

CLI:
    python -m modes.pathway_integration --gene results/modes/PUB_GSE193136_deg.csv \
        --gene-id gene_name --metab results/modes/GSE006_metab_human_metab.csv \
        --metab-id Name --pathways panels/pathways_lipid.json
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


def _pfdr(p):
    p = np.asarray(p, float)
    order = np.argsort(p); n = len(p); q = np.empty(n); prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        i = n - rank
        prev = min(prev, p[idx] * n / i)
        q[idx] = prev
    return q


def run(gene_csv, metab_csv, pathways=None, gene_id="gene_name", metab_id="Name",
        sig=0.05, background=20000, out_dir=None):
    pathways = pathways or os.path.join(ROOT, "panels", "pathways_lipid.json")
    pw = json.load(open(pathways, encoding="utf-8"))["pathways"]

    g = pd.read_csv(os.path.expanduser(gene_csv))
    m = pd.read_csv(os.path.expanduser(metab_csv))
    gcol = gene_id if gene_id in g.columns else ("symbol" if "symbol" in g.columns else "id")
    g["_sym"] = g[gcol].astype(str).str.upper()
    g["_dir"] = np.sign(g["log2FC"])
    gsig = g[g["pval"] < sig] if "pval" in g.columns else g
    gset = set(gsig["_sym"])
    m["_name"] = m[metab_id].astype(str).str.lower()
    m["_dir"] = np.sign(m["log2FC"])
    msig = m[m["pval"] < sig] if "pval" in m.columns else m
    n_g_all, n_m_all = len(g), len(m)

    rows = []
    for name, d in pw.items():
        genes = [x.upper() for x in d["genes"]]
        kws = [k.lower() for k in d["metabolites"]]
        # gene side
        n_g = len(genes)
        k_g = len([x for x in genes if x in gset])
        p_g = stats.hypergeom.sf(k_g - 1, background, n_g, len(gset)) if k_g else 1.0
        dir_g = np.sign(gsig[gsig["_sym"].isin(genes)]["_dir"].mean()) if k_g else 0
        # metabolite side (keyword match)
        mmask = m["_name"].apply(lambda s: any(k in s for k in kws))
        n_m = int(mmask.sum())
        k_m = int((mmask & (m["pval"] < sig)).sum()) if "pval" in m.columns else n_m
        p_m = stats.hypergeom.sf(k_m - 1, n_m_all, n_m, len(msig)) if (k_m and n_m) else 1.0
        dir_m = np.sign(msig[msig["_name"].apply(lambda s: any(k in s for k in kws))]["_dir"].mean()) \
            if k_m else 0
        consistent = bool(dir_g != 0 and dir_m != 0 and dir_g == dir_m)
        rows.append({"pathway": name, "gene_hits": k_g, "gene_n": n_g, "gene_p": p_g,
                     "gene_dir": int(dir_g), "metab_hits": k_m, "metab_n": n_m, "metab_p": p_m,
                     "metab_dir": int(dir_m), "consistent": consistent})

    out = pd.DataFrame(rows)
    out["gene_q"] = _pfdr(out["gene_p"])
    out["metab_q"] = _pfdr(out["metab_p"])
    out = out.sort_values(["gene_p", "metab_p"])
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/pathways")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "pathway_integration.csv")
    out.to_csv(path, index=False)
    return {"mode": "pathway_integration", "n_pathways": len(out),
            "n_consistent": int(out["consistent"].sum()), "out": path}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene", required=True)
    ap.add_argument("--gene-id", default="gene_name")
    ap.add_argument("--metab", required=True)
    ap.add_argument("--metab-id", default="Name")
    ap.add_argument("--pathways", default=None)
    a = ap.parse_args()
    info = run(a.gene, a.metab, a.pathways, a.gene_id, a.metab_id)
    print(info)
    print(pd.read_csv(info["out"]).to_string(index=False))


if __name__ == "__main__":
    main()
