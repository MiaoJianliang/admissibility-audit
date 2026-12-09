"""Mode: figure_report — journal-ready figures from DOR result tables.

Reads the cross-cohort result CSVs and emits figures into results/figures/:
  reliability_forest.png    per-gene meta_z colored by reliability class
  cohort_direction.png      cohort x gene signed-z heatmap (direction/conflict)
  calibration.png           std_p vs empirical_p (reliability calibration)
  conflict_summary.png      resolution counts from meta_conflict

CLI:
    python -m modes.figure_report --meta-dir results/meta_curated_mouse
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

CLASS_COLOR = {
    "robust": "#1b7837", "sensitive": "#2f6fd0", "suggestive": "#7fbf7b", "unreplicated": "#9b8ec4",
    "fragile": "#f4a582", "unreliable": "#b2182b", "context_specific": "#762a83",
}


def _load(meta_dir, name):
    p = os.path.join(meta_dir, name)
    return pd.read_csv(p) if os.path.exists(p) else None


def _save(fig, out_dir, stem):
    os.makedirs(out_dir, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out_dir, f"{stem}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    return os.path.join(out_dir, f"{stem}.png")


def forest(rel, out_dir, top=20):
    d = rel.sort_values("meta_z").head(top)
    colors = [CLASS_COLOR.get(c, "#888") for c in d["reliability_class"]]
    fig, ax = plt.subplots(figsize=(5, max(3, 0.3 * len(d))))
    y = np.arange(len(d))
    ax.barh(y, d["meta_z"], color=colors)
    ax.set_yticks(y, d["id"])
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("meta z-score (Stouffer, signed)")
    ax.set_title(f"Cross-cohort reliability (top {len(d)})")
    handles = [plt.Line2D([0], [0], color=c, lw=6, label=k) for k, c in CLASS_COLOR.items()
               if k in set(d["reliability_class"])]
    if handles:
        ax.legend(handles=handles, fontsize=7, loc="lower right")
    return _save(fig, out_dir, "reliability_forest")


def direction_heatmap(md, out_dir, top=25):
    zc = [c for c in md.columns if c.startswith("z_")]
    if not zc:
        return None
    md = md.copy()
    md["_abs"] = md[zc].abs().mean(axis=1)
    d = md.sort_values("_abs", ascending=False).head(top)
    M = d[zc].astype(float).values
    fig, ax = plt.subplots(figsize=(max(6, 0.35 * len(zc)), max(4, 0.28 * len(d))))
    v = np.nanmax(np.abs(M)) or 1.0
    im = ax.imshow(M, cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    ax.set_yticks(range(len(d)), d["id"], fontsize=7)
    ax.set_xticks(range(len(zc)), [c[2:] for c in zc], rotation=90, fontsize=6)
    ax.set_title("Per-cohort signed z (blue=down, red=up)")
    fig.colorbar(im, ax=ax, shrink=0.5, label="z")
    return _save(fig, out_dir, "cohort_direction")


def calibration(rel, out_dir):
    d = rel.dropna(subset=["std_p", "empirical_p"])
    if d.empty:
        return None
    fig, ax = plt.subplots(figsize=(4.5, 4.5))
    ax.scatter(d["std_p"], d["empirical_p"], s=18, alpha=0.7)
    lim = [min(d["std_p"].min(), d["empirical_p"].min()) * 0.5, 1.0]
    ax.plot(lim, lim, "k--", lw=0.8, label="y = x")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("standard p (assumes N(0,1) z)")
    ax.set_ylabel("empirical p (genome background null)")
    ax.set_title("Reliability calibration")
    ax.legend(fontsize=8)
    return _save(fig, out_dir, "calibration")


def conflict_summary(mc, out_dir):
    if mc is None or "resolution" not in mc.columns:
        return None
    vc = mc["resolution"].value_counts()
    fig, ax = plt.subplots(figsize=(4.5, 3))
    ax.bar(vc.index, vc.values, color="#4a6fa5")
    ax.set_ylabel("n genes")
    ax.set_title("Conflict resolution")
    plt.xticks(rotation=30, ha="right", fontsize=8)
    return _save(fig, out_dir, "conflict_summary")


def run(meta_dir=None, out_dir=None, top=25):
    proj = os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data"))
    meta_dir = os.path.expanduser(meta_dir or os.path.join(proj, "results", "meta"))
    out_dir = os.path.expanduser(out_dir or os.path.join(proj, "results", "figures"))
    rel = _load(meta_dir, "reliability.csv")
    md = _load(meta_dir, "meta_direction.csv")
    mc = _load(meta_dir, "meta_conflict.csv")
    made = []
    if rel is not None:
        made += [forest(rel, out_dir, top)]
        made += [calibration(rel, out_dir)]
    if md is not None:
        made += [direction_heatmap(md, out_dir, top)]
    if mc is not None:
        made += [conflict_summary(mc, out_dir)]
    made = [m for m in made if m]
    return {"mode": "figure_report", "meta_dir": meta_dir, "out_dir": out_dir,
            "figures": made}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta-dir")
    ap.add_argument("--out-dir")
    ap.add_argument("--top", type=int, default=25)
    a = ap.parse_args()
    print(json.dumps(run(a.meta_dir, a.out_dir, a.top), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
