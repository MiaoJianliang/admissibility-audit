"""Mode: direction-aware cross-layer triangulation + conflict detection.

Joins several mode outputs (each with columns id, direction, log2FC, pval) on a
shared id (gene symbol / metabolite), then scores agreement and flags conflicts.

A layer's `direction` is +1 (up in DOR) or -1 (down in DOR). Conflicting layers
(different signs) are flagged, never averaged into one direction.

CLI:
    python -m modes.triangulate \
        --layer tx=~/.../GSE003_vcd_mouse_deg.csv:gene_name \
        --layer metab=~/.../GSE006_metab_human_metab.csv:Name
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def run(layers, out_dir=None, min_layers=2):
    merged = None
    for name, path, icol in layers:
        df = pd.read_csv(os.path.expanduser(path))
        if icol not in df.columns:
            for cand in ("gene_name", "symbol", "id", "Name"):
                if cand in df.columns:
                    icol = cand
                    break
        has_res = "resolution" in df.columns
        cols = [icol, "direction", "log2FC", "pval"] + (["resolution"] if has_res else [])
        sub = df[cols].rename(columns={icol: "id"}).copy()
        # resolution-aware: drop unstable/low_power; weight by resolution
        if has_res:
            sub = sub[~sub["resolution"].isin(["unstable", "low_power"])]
            wmap = {"consistent": 1.0, "consistent_heterogeneous": 0.8,
                    "context_specific": 0.6, "contested": 0.3}
            sub["_w"] = sub["resolution"].map(wmap).fillna(0.5)
        else:
            sub["_w"] = 1.0
        sub = sub[["id", "direction", "log2FC", "pval", "_w"]]
        sub["id"] = sub["id"].astype(str).str.upper()
        sub = sub.dropna(subset=["direction"])
        sub = sub.groupby("id", as_index=False).first()
        sub.columns = ["id", f"dir_{name}", f"lfc_{name}", f"p_{name}", f"w_{name}"]
        merged = sub if merged is None else merged.merge(sub, on="id", how="outer")

    dcols = [c for c in merged.columns if c.startswith("dir_")]
    wcols = [c for c in merged.columns if c.startswith("w_")]
    merged["n_layers"] = merged[dcols].notna().sum(axis=1)
    merged["n_up"] = (merged[dcols] > 0).sum(axis=1)
    merged["n_down"] = (merged[dcols] < 0).sum(axis=1)
    merged["n_agree"] = merged[["n_up", "n_down"]].max(axis=1)
    merged["conflict"] = (merged["n_up"] > 0) & (merged["n_down"] > 0)
    # weighted directional score in [-1, 1]
    dv = merged[dcols].values.astype(float)
    wv = merged[wcols].values.astype(float)
    num = np.nansum(dv * wv, axis=1)
    den = np.nansum(np.where(np.isnan(dv), 0.0, wv), axis=1)
    merged["score_w"] = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    merged["score"] = merged["n_agree"] / merged["n_layers"].replace(0, np.nan)
    merged = merged[merged["n_layers"] >= min_layers]
    merged = merged.sort_values(["score", "n_agree"], ascending=False)

    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "triangulation.csv")
    merged.to_csv(out, index=False)
    return {"mode": "triangulate", "n_layers": len(layers),
            "n_targets": len(merged),
            "n_conflict": int(merged["conflict"].sum()), "out": out}


def _parse_layer(s: str):
    name, rest = s.split("=", 1)
    if ":" in rest:
        path, icol = rest.rsplit(":", 1)
    else:
        path, icol = rest, "id"
    return name, path, icol


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--layer", action="append", required=True,
                    help="name=path:id_col (repeatable)")
    ap.add_argument("--min-layers", type=int, default=2)
    a = ap.parse_args()
    info = run([_parse_layer(x) for x in a.layer], min_layers=a.min_layers)
    print(info)
    print(pd.read_csv(info["out"]).head(20).to_string(index=False))


if __name__ == "__main__":
    main()
