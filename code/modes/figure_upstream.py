"""Mode: figure_upstream — upstream-regulator story figure.

Panel A: TF -> target regulatory network (curated links).
Panel B: upstream TF enrichment (overlap / -log10 p).

CLI:
    python -m modes.figure_upstream --tf results/upstream/upstream_tfs.csv \
        --edges results/upstream/upstream_edges.csv --title "DOR cholesterol axis"
"""

from __future__ import annotations

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def run(tf_csv, edge_csv, out_dir=None, top_tfs=8, title="Upstream regulators"):
    tf = pd.read_csv(tf_csv)
    ed = pd.read_csv(edge_csv)
    tf = tf.sort_values("pval")
    keep = list(tf["tf"].head(top_tfs))
    ed = ed[ed["tf"].isin(keep)]
    targets = sorted(set(ed["target"]))

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14, 7), gridspec_kw={"width_ratios": [1.5, 1]})

    # Panel A: network
    pos = {}
    ty = np.linspace(0.05, 0.95, max(len(keep), 1))
    for i, t in enumerate(keep):
        pos[t] = (0.0, ty[i])
    gy = np.linspace(0.02, 0.98, max(len(targets), 1))
    for i, t in enumerate(targets):
        pos[t] = (1.0, gy[i])
    G = nx.DiGraph()
    for _, r in ed.iterrows():
        G.add_edge(r["tf"], r["target"])
    nsz_tf = {r["tf"]: 200 + 120 * r["n_overlap"] for _, r in tf.set_index("tf").loc[keep].reset_index().iterrows()}
    nx.draw_networkx_nodes(G, pos, nodelist=keep, node_color="#2166ac",
                           node_size=[nsz_tf.get(t, 300) for t in keep], ax=axA)
    nx.draw_networkx_nodes(G, pos, nodelist=targets, node_color="#b2182b",
                           node_size=180, ax=axA)
    nx.draw_networkx_edges(G, pos, edge_color="#999999", alpha=0.4, arrows=False, ax=axA)
    nx.draw_networkx_labels(G, pos, font_size=8, ax=axA)
    axA.set_title(f"A  Upstream TF-target network ({title})", fontsize=11)
    axA.axis("off")

    # Panel B: enrichment
    tt = tf.head(12).iloc[::-1]
    axB.barh(tt["tf"], -np.log10(tt["pval"].clip(lower=1e-300)), color="#2166ac")
    axB.set_xlabel("-log10(p)   (hypergeometric enrichment)")
    axB.set_title("B  Upstream TF enrichment", fontsize=11)

    out_dir = out_dir or os.path.join(ROOT, "results", "figures")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "upstream_network.png")
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return {"mode": "figure_upstream", "out": out, "n_tfs": len(keep), "n_targets": len(targets)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tf", required=True)
    ap.add_argument("--edges", required=True)
    ap.add_argument("--top-tfs", type=int, default=8)
    ap.add_argument("--title", default="Upstream regulators")
    a = ap.parse_args()
    print(run(a.tf, a.edges, top_tfs=a.top_tfs, title=a.title))


if __name__ == "__main__":
    main()
