"""Real same-context replication benchmark (mouse ovary cohorts).

Uses the governed standard matrices (data/processed/rnaseq/<id>/matrix.tsv) for a
curated set of mouse-ovary datasets with clear case/control labels. Computes the
per-gene direction per cohort (genome-wide), then leave-one-cohort-out (LOO):
discover genes with a consistent direction on the others and test whether they
replicate in the held-out cohort (vs the all-gene baseline).

Run: python benchmark/real_replication.py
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
MAT = os.path.join(ROOT, "data", "processed", "rnaseq")
OUT = os.path.join(ROOT, "results", "benchmark")

# curated case/control group PREFIXES (mouse ovary, same context)
CONFIG = {
    "GSE002_lps_mouse": {"case": ["LPS1", "LPS3", "LPS5"], "control": ["CON"]},
    "GSE003_vcd_mouse": {"case": ["VCD"], "control": ["V_"]},
    "GSE004_mt_mouse": {"case": ["LPS1", "LPS2", "LPS3", "LPS4", "LPS5"], "control": ["NC"]},
    "PUB_GSE306544": {"case": ["KO"], "control": ["Ctrl"]},
    "PUB_GSE273770": {"case": ["cKO"], "control": ["CON"]},
    "PUB_GSE285194": {"case": ["DEF", "HET"], "control": ["WT"]},
    "PUB_GSE122547": {"case": ["13F_Ibu"], "control": ["13F_ctl"]},
    "PUB_GSE201098": {"case": ["M"], "control": ["C"]},
    "PUB_GSE234050": {"case": ["Eif4enif1"], "control": ["WT"]},
    "PUB_GSE310764": {"case": ["S18m", "S22m"], "control": ["S8wk"]},
}
PANELS = ["cholesterol_synthesis", "fatty_acid_synthesis", "fatty_acid_oxidation",
          "sphingolipid", "phospholipid", "eicosanoid", "bile_acid", "steroidogenesis",
          "metabolism_core"]  # lipid metabolism + core (non-targeted) metabolism


def panel_genes():
    g = set()
    for p in PANELS:
        d = json.load(open(os.path.join(ROOT, "panels", f"{p}.json"), encoding="utf-8"))
        g |= {x.upper() for x in d["genes"]}
    return g


def direction(mid, genes):
    fp = os.path.join(MAT, mid, "matrix.tsv")
    if not os.path.exists(fp):
        return None
    m = pd.read_csv(fp, sep="\t", index_col=0)
    cfg = CONFIG[mid]
    case = [c for c in m.columns if any(str(c).startswith(p) for p in cfg["case"])]
    ctrl = [c for c in m.columns if any(str(c).startswith(p) for p in cfg["control"])]
    if len(case) < 2 or len(ctrl) < 2:
        return None
    m = np.log2(m + 1.0)
    out = {}
    for g in genes:
        if g not in m.index:
            continue
        a = pd.to_numeric(m.loc[g, case], errors="coerce").dropna().values
        b = pd.to_numeric(m.loc[g, ctrl], errors="coerce").dropna().values
        if len(a) < 2 or len(b) < 2:
            continue
        lfc = a.mean() - b.mean()
        out[g] = int(np.sign(lfc))
    return out


def main():
    genes = panel_genes()
    dirs = {}
    for mid in CONFIG:
        d = direction(mid, genes)
        if d:
            dirs[mid] = d
    print("cohorts with usable directions:", list(dirs))
    results = {}
    for held in list(dirs):
        disc = {k: v for k, v in dirs.items() if k != held}
        if not disc:
            continue
        common = set.intersection(*[set(v) for v in disc.values()]) & set(dirs[held])
        # selected = direction agrees in >=70% of discovery cohorts (tolerates heterogeneity)
        sel = set()
        for g in common:
            signs = [disc[k][g] for k in disc]
            if max(signs.count(1), signs.count(-1)) / len(signs) >= 0.7:
                sel.add(g)
        if not sel:
            continue
        ref = {g: (1 if sum(disc[k][g] for k in disc) >= 0 else -1) for g in common}
        rel = np.mean([dirs[held][g] == ref[g] for g in sel])
        base = np.mean([dirs[held][g] == ref[g] for g in common])
        results[held] = {"n_common": len(common), "n_selected": len(sel),
                         "selected_replication": round(float(rel), 3),
                         "baseline_replication": round(float(base), 3)}
    os.makedirs(OUT, exist_ok=True)
    json.dump(results, open(os.path.join(OUT, "real_replication.json"), "w"), indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
