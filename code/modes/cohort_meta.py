"""Mode: cohort_meta — orchestrates per-cohort evidence extraction + cross-cohort
meta and graded reliability.

For each requested cohort it computes per-gene log2FC + Welch p from the governed
matrix (`data/processed/rnaseq/<id>/matrix.tsv`) using the case/control groups in
`catalog/groups_inferred.json`, then feeds every cohort as a layer into
`meta_direction`, `meta_conflict`, and `reliability`.

Pure data-driven: no numbers are invented; cohorts without resolvable
case+control (or without a governed matrix) are skipped and reported.

CLI:
    python -m modes.cohort_meta --datasets A,B --species mouse
    python -m modes.cohort_meta --datasets A,B --panel panels/<optional>.json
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
from modes import meta_conflict, meta_direction, reliability  # noqa: E402

try:  # domain knowledge layer (optional)
    from knowledge import kb as _kb
except Exception:  # noqa: BLE001
    _kb = None


def _proj() -> str:
    return os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data"))


def load_panel_genes(paths) -> set[str]:
    genes = set()
    for p in paths:
        p = os.path.expanduser(p)
        if not os.path.exists(p):
            continue
        d = json.load(open(p, encoding="utf-8"))
        gs = d.get("groups") or {d.get("name", "p"): d.get("genes", [])}
        for g in gs.values():
            for x in g:
                genes.add(str(x).upper())
    return genes


def _class_map(proj):
    m = {}
    cp = os.path.join(proj, "catalog", "cohort_classes.json")
    if os.path.exists(cp):
        for c, ids in json.load(open(cp, encoding="utf-8")).items():
            if c.startswith("_"):
                continue
            for i in ids:
                m[i] = c
    return m


def default_target_panels(proj):
    """Selectable screen target.

    - `DOR_MODULES=hypoxia,senescence`  -> screen ONLY these modules (any biology)
    - default                            -> required lipid panels (+ metabolism_core
                                            unless DOR_NONTARGETED=0)
    """
    mods = [m.strip() for m in os.environ.get("DOR_MODULES", "").replace(",", " ").split() if m.strip()]
    if mods:
        panels = []
        for m in mods:
            p = os.path.join(proj, "panels", f"{m}.json")
            if os.path.exists(p):
                panels.append(p)
        return panels
    panels = []
    idx = os.path.join(proj, "panels", "index.json")
    if os.path.exists(idx):
        for x in json.load(open(idx, encoding="utf-8")):
            if x.get("required") and x.get("category") == "A_lipid_metabolism":
                panels.append(os.path.join(proj, "panels", f"{x['name']}.json"))
    if os.environ.get("DOR_NONTARGETED", "1") != "0":
        p = os.path.join(proj, "panels", "metabolism_core.json")
        if os.path.exists(p):
            panels.append(p)
    return panels


def run(datasets=None, panel_files=None, out_dir=None, groups_path=None,
        matrix_root=None, classes=None, species=None, n_perm=2000, genome=None):
    proj = _proj()
    out_dir = os.path.expanduser(out_dir or os.path.join(proj, "results", "meta"))
    # target set: lipid metabolism (required A_) + core/non-targeted metabolism.
    # Genome mode (DOR_GENOME=1 / genome=True) screens ALL genes instead, so
    # causal genes outside the metabolic panel are not structurally missed.
    genome = (os.environ.get("DOR_GENOME") == "1") if genome is None else genome
    if genome:
        panel_files = []
    elif panel_files is None:
        panel_files = default_target_panels(proj)
    genes = load_panel_genes(panel_files)
    groups_path = os.path.expanduser(groups_path or os.path.join(proj, "catalog", "groups_inferred.json"))
    G = json.load(open(groups_path, encoding="utf-8"))
    mroot = os.path.expanduser(matrix_root or os.path.join(proj, "data", "processed", "rnaseq"))
    NAME = {}
    internal_ids: set[str] = set()
    cat_path = os.path.join(proj, "catalog", "catalog.json")
    if os.path.exists(cat_path):
        for d in json.load(open(cat_path, encoding="utf-8")).get("datasets", []):
            NAME[d.get("id")] = d.get("name", "")
            if d.get("origin") == "internal":
                internal_ids.add(d.get("id"))
    if datasets is None:
        fp = os.path.join(proj, "catalog", "final_dor_set.csv")
        datasets = [l.split(",")[0].strip() for l in open(fp, encoding="utf-8")
                    if l.split(",")[0].strip()]
    datasets = [x for x in datasets if x and x.lower() != "id"]
    # Own/internal data is never part of discovery (removed from the framework).
    if internal_ids:
        datasets = [x for x in datasets if x not in internal_ids]
    cls_map = _class_map(proj)

    pdir = os.path.join(out_dir, "_panel")
    gdir = os.path.join(out_dir, "_genome")
    os.makedirs(pdir, exist_ok=True)
    os.makedirs(gdir, exist_ok=True)
    layers, glayers, skipped = [], [], []
    for did in datasets:
        v = G.get(did)
        if not v or not v.get("case") or not v.get("control"):
            skipped.append((did, "no case/control"))
            continue
        if classes:
            cls = cls_map.get(did)
            if cls is None and _kb is not None:
                cls = _kb.model_class(NAME.get(did, ""), did)
            if cls not in classes:
                continue
        if species and str(v.get("species")) != species:
            continue
        f = os.path.join(mroot, did, "matrix.tsv")
        if not os.path.exists(f):
            skipped.append((did, "no governed matrix"))
            continue
        df = pd.read_csv(f, sep="\t", index_col=0)
        cc = [c for g in v["case"] for c in v["groups"].get(g, []) if c in df.columns]
        kc = [c for g in v["control"] for c in v["groups"].get(g, []) if c in df.columns]
        if not cc or not kc:
            skipped.append((did, "case/control columns missing"))
            continue
        D = df[cc].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        C = df[kc].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        lfc = np.log2((D.mean(axis=1) + 1) / (C.mean(axis=1) + 1))
        p = stats.ttest_ind(D.values, C.values, axis=1, equal_var=False).pvalue
        out = pd.DataFrame({"symbol": df.index.astype(str).str.upper(),
                            "log2FC": lfc.values, "pval": p})
        out = out.replace([np.inf, -np.inf], np.nan).dropna()
        full = out.groupby("symbol", as_index=False).first()
        panel = full[full["symbol"].isin(genes)] if genes else full
        if panel.empty:
            skipped.append((did, "no genes"))
            continue
        pp = os.path.join(pdir, f"{did}.csv")
        panel.to_csv(pp, index=False)
        gp = os.path.join(gdir, f"{did}.csv")
        full.to_csv(gp, index=False)
        layers.append((did, pp, "symbol"))
        glayers.append((did, gp, "symbol"))

    if len(layers) < 2:
        return {"mode": "cohort_meta", "status": "insufficient",
                "n_cohorts": len(layers), "skipped": skipped}
    md = meta_direction.run(layers, out_dir=out_dir, id_col="symbol")
    mc = meta_conflict.run(layers, out_dir=out_dir)
    rl = reliability.run(glayers, out_dir=out_dir, panel=(genes or None), n_perm=n_perm)
    return {"mode": "cohort_meta", "status": "ok", "n_cohorts": len(layers),
            "out_dir": out_dir, "genome": bool(genome), "skipped": skipped,
            "meta_direction": md, "meta_conflict": mc, "reliability": rl}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", help="comma-separated ids (default: final_dor_set)")
    ap.add_argument("--panel", action="append")
    ap.add_argument("--out-dir")
    ap.add_argument("--species")
    ap.add_argument("--class", action="append", dest="classes")
    ap.add_argument("--n-perm", type=int, default=2000)
    ap.add_argument("--genome", action="store_true",
                    help="screen all genes instead of the metabolic target panel")
    a = ap.parse_args()
    ds = [x.strip() for x in a.datasets.split(",")] if a.datasets else None
    info = run(datasets=ds, panel_files=a.panel, out_dir=a.out_dir,
               species=a.species, classes=a.classes, n_perm=a.n_perm,
               genome=a.genome or None)
    print(json.dumps(info, ensure_ascii=False, indent=2, default=str))


if __name__ == "__main__":
    main()
