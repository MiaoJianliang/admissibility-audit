"""Mode: upstream_regulators — upstream TF inference via TF-target enrichment.

Given a target gene set, score each curated upstream TF by the fraction of its
known targets present in the set (hypergeometric enrichment), and emit the
supporting TF->target edges for the network figure. No expression-scale
artifacts (uses curated regulatory links, TRRUST/ChEA style).

CLI:
    python -m modes.upstream_regulators --targets HMGCR,SQLE,... \
        --tf-map panels/tf_targets_lipid.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def run(targets, tf_map=None, background=20000, out_dir=None):
    tf_map = tf_map or os.path.join(ROOT, "panels", "tf_targets_lipid.json")
    links = json.load(open(tf_map, encoding="utf-8"))["links"]
    targets = {g.upper() for g in targets}

    rows, edges = [], []
    for tf, tlist in links.items():
        tl = [t.upper() for t in tlist]
        overlap = [t for t in tl if t in targets]
        k, n = len(overlap), len(tl)
        # hypergeometric enrichment of TF's targets within the target set
        expected = n * len(targets) / background
        p = stats.hypergeom.sf(k - 1, background, n, len(targets)) if k > 0 else 1.0
        rows.append({"tf": tf, "n_targets_known": n, "n_overlap": k,
                     "fraction": k / n, "enrichment": k / expected if expected else 0.0,
                     "pval": p})
        for t in overlap:
            edges.append({"tf": tf, "target": t})
    tf_tab = pd.DataFrame(rows).sort_values(["pval", "n_overlap"], ascending=[True, False])
    ed = pd.DataFrame(edges)

    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/upstream")
    os.makedirs(out_dir, exist_ok=True)
    tf_path = os.path.join(out_dir, "upstream_tfs.csv")
    ed_path = os.path.join(out_dir, "upstream_edges.csv")
    tf_tab.to_csv(tf_path, index=False)
    ed.to_csv(ed_path, index=False)
    return {"mode": "upstream_regulators", "n_targets": len(targets),
            "n_tfs": len(links), "n_edges": len(edges),
            "top_tfs": tf_tab.head(8).to_dict("records"), "tf_out": tf_path, "edge_out": ed_path}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True, help="comma-separated symbols")
    ap.add_argument("--tf-map", default=None)
    a = ap.parse_args()
    info = run(a.targets.split(","), a.tf_map)
    print(json.dumps({k: v for k, v in info.items() if k != "top_tfs"}, indent=2))
    for r in info["top_tfs"]:
        print(f"  {r['tf']:<8} overlap={r['n_overlap']}/{r['n_targets_known']}  p={r['pval']:.2g}")


if __name__ == "__main__":
    main()
