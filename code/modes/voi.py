"""Mode: voi — value-of-information for active evidence acquisition.

Given the current per-target belief (e.g., gate_confidence) and a set of
candidate evidence layers (each with a gene coverage set and a reliability r),
estimate the expected information gain (mutual information) of adding each
layer, and rank which evidence to acquire NEXT.

voI(layer) = sum over covered targets of MI( p_target , test_accuracy=r )
MI for a Bernoulli(p) state and a test with accuracy r:
    P(y=1) = p*r + (1-p)*(1-r)
    p1 = P(true=1|y=1), p0 = P(true=1|y=0)
    MI = H(p) - [P(y=1) H(p1) + P(y=0) H(p0)]

CLI:
    python -m modes.voi --state results/modes/evidence_gate.csv \
        --layers panels/voi_layers.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def _H(p):
    p = np.clip(p, 1e-9, 1 - 1e-9)
    return -p * np.log2(p) - (1 - p) * np.log2(1 - p)


def _mi(p, r):
    py1 = p * r + (1 - p) * (1 - r)
    py0 = 1 - py1
    p1 = p * r / py1 if py1 > 0 else 0.0
    p0 = p * (1 - r) / py0 if py0 > 0 else 0.0
    return _H(p) - (py1 * _H(p1) + py0 * _H(p0))


def run(state_csv, layers_json, conf_col="gate_confidence", id_col="id", out_dir=None):
    st = pd.read_csv(os.path.expanduser(state_csv))
    if conf_col not in st.columns:
        return {"mode": "voi", "status": "missing",
                "message": f"no {conf_col} column (run evidence_gate first)"}
    idc = id_col if id_col in st.columns else st.columns[0]
    layers = json.load(open(os.path.expanduser(layers_json), encoding="utf-8"))["layers"]

    rows = []
    for name, spec in layers.items():
        genes = {g.upper() for g in spec.get("genes", [])}
        r = float(spec.get("reliability", 0.8))
        cov = st[st[idc].astype(str).str.upper().isin(genes)] if genes else st
        if genes:
            voi = float(np.sum([_mi(p, r) for p in cov[conf_col].clip(1e-6, 1 - 1e-6)]))
        else:
            voi = float(np.sum([_mi(p, r) for p in cov[conf_col].clip(1e-6, 1 - 1e-6)]))
        rows.append({"layer": name, "reliability": r, "n_covered": int(len(cov)),
                     "total_voi": round(voi, 4),
                     "mean_voi_per_target": round(voi / max(len(cov), 1), 4)})
    out = pd.DataFrame(rows).sort_values("total_voi", ascending=False)
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/voi")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "voi_ranking.csv")
    out.to_csv(path, index=False)
    return {"mode": "voi", "n_layers": len(layers), "top": out.head(5)["layer"].tolist(), "out": path}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", required=True)
    ap.add_argument("--layers", required=True)
    a = ap.parse_args()
    info = run(a.state, a.layers)
    print(info)
    print(pd.read_csv(info["out"]).to_string(index=False))


if __name__ == "__main__":
    main()
