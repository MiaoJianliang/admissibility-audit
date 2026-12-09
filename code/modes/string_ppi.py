"""Mode: string_ppi — STRING PPI network + hub genes (degree).

Queries the public STRING API for the PPI network of a gene set, then ranks hub
genes by weighted degree (sum of interaction scores).

CLI:
    python -m modes.string_ppi --genes HMGCR,SQLE,... --species 9606
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
import requests

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def run(genes, species=9606, required_score=400, top_k=15, out_dir=None):
    ids = "%0d".join(genes)
    url = (f"https://string-db.org/api/tsv/network?identifiers={ids}"
           f"&species={species}&required_score={required_score}")
    try:
        r = requests.get(url, timeout=90)
        r.raise_for_status()
    except Exception as exc:  # noqa: BLE001
        return {"mode": "string_ppi", "status": "missing",
                "message": f"STRING API unavailable: {exc}"}
    lines = [l for l in r.text.strip().splitlines() if l and not l.startswith("stringId")]
    if not lines:
        return {"mode": "string_ppi", "status": "empty", "message": "no interactions returned"}
    edges = []
    deg: dict[str, float] = {}
    for line in lines:
        f = line.split("\t")
        a, b, sc = f[2], f[3], float(f[5])
        edges.append({"a": a, "b": b, "score": sc})
        deg[a] = deg.get(a, 0.0) + sc
        deg[b] = deg.get(b, 0.0) + sc
    hub = pd.DataFrame(sorted(deg.items(), key=lambda x: -x[1]), columns=["gene", "weighted_degree"])

    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/ppi")
    os.makedirs(out_dir, exist_ok=True)
    e_p = os.path.join(out_dir, "string_edges.csv")
    h_p = os.path.join(out_dir, "string_hubs.csv")
    pd.DataFrame(edges).to_csv(e_p, index=False)
    hub.to_csv(h_p, index=False)
    return {"mode": "string_ppi", "status": "ok", "n_genes": len(genes),
            "n_edges": len(edges), "top_hubs": hub.head(top_k)["gene"].tolist(),
            "edges_out": e_p, "hubs_out": h_p}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True)
    ap.add_argument("--species", type=int, default=9606)
    a = ap.parse_args()
    print(run(a.genes.split(","), a.species))


if __name__ == "__main__":
    main()
