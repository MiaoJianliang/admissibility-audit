"""Mode: smr — summary-data-based MR (SMR) between eQTL and GWAS.

At the top eQTL SNP, the SMR effect of gene expression on the trait is
b = beta_GWAS / beta_eQTL, with se(b) = se_GWAS / |beta_eQTL| and a chi-square
test of b != 0. (HEIDI pleiotropy test is NOT implemented here — flag it.)

CLI (simulate):  python -m modes.smr --simulate
CLI (real):      python -m modes.smr --eqtl eqtl.csv --gwas gwas.csv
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


def smr(eqtl_beta, eqtl_se, gwas_beta, gwas_se):
    eqtl_beta = np.asarray(eqtl_beta, float)
    gwas_beta = np.asarray(gwas_beta, float)
    gwas_se = np.asarray(gwas_se, float)
    top = np.argmax(np.abs(eqtl_beta / eqtl_se))
    b = gwas_beta[top] / eqtl_beta[top]
    se = gwas_se[top] / abs(eqtl_beta[top])
    chi2 = (b / se) ** 2
    p = stats.chi2.sf(chi2, 1)
    return {"top_snp_index": int(top), "b_SMR": float(b), "se_SMR": float(se),
            "chi2": float(chi2), "p": float(p),
            "note": "HEIDI pleiotropy test not implemented"}


def run(eqtl_csv=None, gwas_csv=None, simulate=False, n_snp=100, seed=2):
    if simulate:
        rng = np.random.default_rng(seed)
        cb = rng.integers(0, n_snp)
        pos = np.zeros(n_snp); pos[cb] = 1.0
        e = pos * 0.8 + rng.normal(0, 0.1, n_snp)
        g = pos * 0.5 + rng.normal(0, 0.1, n_snp)
        se = np.full(n_snp, 0.1)
        return {"mode": "smr", "simulate": True, **smr(e, se, g, se)}
    e = pd.read_csv(os.path.expanduser(eqtl_csv))
    g = pd.read_csv(os.path.expanduser(gwas_csv))
    m = e.merge(g, on="snp", suffixes=("_e", "_g"))
    return {"mode": "smr", "n_snp": len(m),
            **smr(m["beta_e"].values, m["se_e"].values, m["beta_g"].values, m["se_g"].values)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--eqtl"); ap.add_argument("--gwas")
    a = ap.parse_args()
    print(run(a.eqtl, a.gwas, a.simulate))


if __name__ == "__main__":
    main()
