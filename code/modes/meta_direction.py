"""Mode: cross-cohort signed meta-direction (Stouffer).

Combines per-dataset panel/DEG results into a per-gene meta direction using
Stouffer's method on signed z-scores, with agreement and conflict detection.

Input layers: CSVs each having a symbol/id column + log2FC + pval.
CLI:
    python -m modes.meta_direction \
        --layer a=results/panels/PUB_A_panel.csv:symbol \
        --layer b=results/panels/PUB_B_panel.csv:symbol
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
from modes import conflict_core as cc  # noqa: E402


def _signed_z(lfc: np.ndarray, p: np.ndarray) -> np.ndarray:
    p = np.clip(p.astype(float), 1e-300, 1.0)
    z = stats.norm.isf(p / 2.0)  # two-sided p -> |z|
    return np.sign(lfc) * z


def run(layers, out_dir=None, id_col="symbol"):
    frames = []
    for name, path, icol in layers:
        df = pd.read_csv(os.path.expanduser(path))
        icol = icol if icol in df.columns else ("symbol" if "symbol" in df.columns else "id")
        keep = df[[icol, "log2FC", "pval"]].dropna().copy()
        keep.columns = ["id", f"lfc_{name}", f"p_{name}"]
        keep["id"] = keep["id"].astype(str).str.upper()
        keep[f"z_{name}"] = _signed_z(keep[f"lfc_{name}"].values, keep[f"p_{name}"].values)
        keep = keep.groupby("id", as_index=False).first()
        frames.append(keep)

    merged = frames[0]
    for f in frames[1:]:
        merged = merged.merge(f, on="id", how="outer")

    zcols = [c for c in merged.columns if c.startswith("z_")]
    Z = merged[zcols].values.astype(float)
    n = np.sum(~np.isnan(Z), axis=1)
    zsum = np.nansum(Z, axis=1)
    meta_z = np.divide(zsum, np.sqrt(n), out=np.zeros_like(zsum), where=n > 0)
    merged["n_cohorts"] = n
    merged["meta_z"] = meta_z
    merged["meta_p"] = 2 * stats.norm.sf(np.abs(meta_z))
    merged["meta_direction"] = np.sign(zsum).astype(int)

    up = np.nansum(Z > 0, axis=1)
    down = np.nansum(Z < 0, axis=1)
    merged["n_up"] = up
    merged["n_down"] = down
    merged["n_agree"] = np.maximum(up, down)
    # `conflict` keeps its ORIGINAL descriptive meaning (mixed signs = complement of
    # unanimity) so existing consumers do not change silently; the calibrated
    # decision is in conflict_calibrated / conflict_p (see conflict_redesign.md).
    merged["conflict"] = (up > 0) & (down > 0)
    merged["consistency"] = merged["n_agree"] / np.maximum(n, 1)

    # ---- calibrated disagreement: vote only with |z|>=z_vote, count effective units ----
    voting = np.abs(Z) >= cc.Z_VOTE
    merged["n_vote"] = voting.sum(axis=1)
    unit_of, n_units_total = cc.cluster_layers(Z, zcols)
    unit_ids = sorted(set(unit_of.values()))
    uidx = np.array([unit_ids.index(unit_of[c]) for c in zcols])
    zu = np.full((Z.shape[0], len(unit_ids)), np.nan)
    for ui in range(len(unit_ids)):
        cols = np.where(uidx == ui)[0]
        sub = np.where(voting[:, cols], Z[:, cols], np.nan)
        with np.errstate(invalid="ignore"):
            zu[:, ui] = np.sign(np.nansum(sub, axis=1))
        zu[np.all(np.isnan(sub), axis=1), ui] = np.nan
    merged["n_units"] = np.sum(~np.isnan(zu), axis=1)
    u_up = np.nansum(zu > 0, axis=1)
    u_down = np.nansum(zu < 0, axis=1)
    merged["u_up"] = u_up
    merged["u_down"] = u_down
    _tab = {}
    def _bp(a, b):
        key = (int(a), int(b))
        if key not in _tab:
            _tab[key] = cc.binom_two_sided(key[0], key[1])
        return _tab[key]
    merged["imbalance_p"] = [_bp(a, b) for a, b in zip(u_up, u_down)]
    merged["discordant"] = (u_up > 0) & (u_down > 0)
    # calibrated = REPLICATED opposition (>=MIN_UNITS significant units per side).
    # The binomial sign test measures consistency (one side dominating), not
    # conflict, so it is kept only as the diagnostic column `imbalance_p`.
    merged["conflict_calibrated"] = (
        (u_up >= cc.MIN_UNITS) & (u_down >= cc.MIN_UNITS))
    merged["min_layers"] = cc.min_layers_for(n_units_total)
    merged = merged.sort_values("meta_p")

    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/meta")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "meta_direction.csv")
    merged.to_csv(out, index=False)
    return {"mode": "meta_direction", "n_layers": len(layers),
            "n_genes": len(merged),
            "n_conflict_descriptive": int(merged["conflict"].sum()),
            "n_conflict_calibrated": int(merged["conflict_calibrated"].sum()),
            "n_effective_units": n_units_total,
            "n_discordant": int(merged["discordant"].sum()), "out": out}


def _parse(s: str):
    name, rest = s.split("=", 1)
    path, icol = (rest.rsplit(":", 1) if ":" in rest else (rest, "symbol"))
    return name, path, icol


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--layer", action="append", required=True, help="name=path:id_col")
    a = ap.parse_args()
    info = run([_parse(x) for x in a.layer])
    print(info)


if __name__ == "__main__":
    main()
