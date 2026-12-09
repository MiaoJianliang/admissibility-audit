"""Mode: lit_exclude — annotate a graded gene table with literature status and
optionally exclude genes that have already been studied.

Uses the pluggable literature backend (Jev). If the backend is not configured,
returns {"status": "missing"} and changes nothing (never fabricates references).

CLI:
    python -m modes.lit_exclude --table results/meta_curated_mouse/reliability.csv \
        --out-dir results/literature --exclude
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from judge.literature import get_literature  # noqa: E402


def run(table, out_dir=None, gene_col="id", backend=None, exclude=False):
    be = get_literature(backend)
    df = pd.read_csv(os.path.expanduser(table))
    col = gene_col if gene_col in df.columns else df.columns[0]
    genes = df[col].astype(str).tolist()
    res = be.studied(genes)
    if res.get("status") != "ok":
        return {"mode": "lit_exclude", "status": res.get("status", "missing"),
                "message": res.get("message", "literature backend unavailable"),
                "n_genes": len(genes), "changed": False}
    studied = res.get("studied", {})
    df["already_studied"] = [bool(studied.get(g, False)) for g in df[col].astype(str)]
    out_dir = os.path.expanduser(out_dir or os.path.join(ROOT, "results", "literature"))
    os.makedirs(out_dir, exist_ok=True)
    p = os.path.join(out_dir, "literature_annotated.csv")
    df.to_csv(p, index=False)
    out = {"mode": "lit_exclude", "status": "ok", "annotated": p,
           "n_genes": len(genes), "n_studied": int(df["already_studied"].sum())}
    if exclude:
        q = os.path.join(out_dir, "genes_unstudied.csv")
        df[~df["already_studied"]].to_csv(q, index=False)
        out["unstudied"] = q
        out["n_unstudied"] = int((~df["already_studied"]).sum())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out-dir")
    ap.add_argument("--gene-col", default="id")
    ap.add_argument("--backend", choices=["jev", "none"])
    ap.add_argument("--exclude", action="store_true")
    a = ap.parse_args()
    print(json.dumps(run(a.table, a.out_dir, a.gene_col, a.backend, a.exclude),
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
