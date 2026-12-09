"""Mode: coloc — colocalization (approximate Bayes factor) between eQTL and GWAS.

Implements the Wakefield single-SNP ABF and the coloc H0-H4 posterior
probabilities (Giambartolomei 2014). PP4 = probability of a SHARED causal
variant (i.e., the gene's expression and the trait share a causal signal).

Input: per-variant eQTL (beta,se) and GWAS (beta,se) in a region.
If no eQTL data is supplied, provide --simulate to test the method.

CLI (simulate):
    python -m modes.coloc --simulate --shared
CLI (real):
    python -m modes.coloc --eqtl eqtl.csv --gwas gwas.csv \
        --eqtl-beta beta --eqtl-se se --gwas-beta beta --gwas-se se
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

W_PRIOR = 0.15 ** 2       # prior variance of true effect
P1 = P2 = 1e-4            # prior prob a SNP is causal in one dataset
P12 = 1e-5                # prior prob of a shared causal SNP


def _abf(beta, se, w=W_PRIOR):
    z = np.asarray(beta) / np.asarray(se)
    r = w / (np.asarray(se) ** 2)          # W / V
    return np.sqrt(1.0 / (1.0 + r)) * np.exp((z ** 2 / 2.0) * r / (1.0 + r))


def coloc(beta1, se1, beta2, se2):
    abf1 = _abf(beta1, se1)
    abf2 = _abf(beta2, se2)
    h4 = float(np.sum(abf1 * abf2))
    l1 = float(np.sum(abf1))
    l2 = float(np.sum(abf2))
    h3 = l1 * l2 - h4
    h1, h2, h0 = l1, l2, 1.0
    n = h0 + P1 * h1 + P2 * h2 + P12 * h3 + P12 * h4
    pp = {"PP0": h0 / n, "PP1": P1 * h1 / n, "PP2": P2 * h2 / n,
          "PP3": P12 * h3 / n, "PP4": P12 * h4 / n}
    return pp


def run(eqtl_csv=None, gwas_csv=None, eqtl_beta="beta", eqtl_se="se",
        gwas_beta="beta", gwas_se="se", simulate=False, shared=True, n_snp=100, seed=0):
    if simulate:
        rng = np.random.default_rng(seed)
        causal = rng.integers(0, n_snp)
        pos = np.zeros(n_snp); pos[causal] = 1.0
        e = pos * 0.8 + rng.normal(0, 0.1, n_snp)
        if shared:
            g = pos * 0.8 + rng.normal(0, 0.1, n_snp)
        else:
            c2 = rng.integers(0, n_snp)
            while c2 == causal:
                c2 = rng.integers(0, n_snp)
            p2 = np.zeros(n_snp); p2[c2] = 1.0
            g = p2 * 0.8 + rng.normal(0, 0.1, n_snp)
        se = np.full(n_snp, 0.1)
        pp = coloc(e, se, g, se)
        return {"mode": "coloc", "simulate": True, "shared": shared, **pp}

    e = pd.read_csv(os.path.expanduser(eqtl_csv))
    g = pd.read_csv(os.path.expanduser(gwas_csv))
    m = e.merge(g, on="snp", suffixes=("_e", "_g"))
    pp = coloc(m[f"{eqtl_beta}_e"].values, m[f"{eqtl_se}_e"].values,
               m[f"{gwas_beta}_g"].values, m[f"{gwas_se}_g"].values)
    return {"mode": "coloc", "n_snp": len(m), **pp}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--shared", action="store_true")
    ap.add_argument("--eqtl"); ap.add_argument("--gwas")
    ap.add_argument("--eqtl-beta", default="beta"); ap.add_argument("--eqtl-se", default="se")
    ap.add_argument("--gwas-beta", default="beta"); ap.add_argument("--gwas-se", default="se")
    ap.add_argument("--n-snp", type=int, default=100)
    a = ap.parse_args()
    print(run(a.eqtl, a.gwas, a.eqtl_beta, a.eqtl_se, a.gwas_beta, a.gwas_se,
              a.simulate, a.shared, a.n_snp))


if __name__ == "__main__":
    main()
