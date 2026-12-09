"""Mode: evidence_gate — System-1 calibrated gating/prioritization of targets.

Consumes a meta_conflict / triangulation table, asks the System-1 judge whether
each target has sufficient consistent evidence, and emits a calibrated gate.

CLI:
    python -m modes.evidence_gate --input results/meta/meta_conflict.csv \
        --id-col id --judge heuristic --threshold 0.6
"""

from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from judge import get_judge  # noqa: E402

INSTR = ("Given the multi-omics evidence (agreement, layers, conflict, "
         "resolution), is there sufficient consistent evidence to advance this "
         "target to validation? Return a probability.")
FIELDS = ("n_agree", "n_cohorts", "n_layers", "n_up", "n_down", "conflict",
          "resolution", "meta_p", "I2", "loo_stability", "score_w")


def run(input_csv, id_col="id", judge="heuristic", threshold=0.6, out_dir=None):
    df = pd.read_csv(os.path.expanduser(input_csv))
    j = get_judge(judge)
    rows = []
    for _, r in df.iterrows():
        state = {k: r[k] for k in FIELDS if k in df.columns}
        try:
            conf = float(j.noul(state, INSTR).get("noul", 0.0))
        except Exception:  # noqa: BLE001
            conf = float("nan")
        rows.append({"id": r[id_col], "gate_confidence": conf,
                     "gate_pass": bool(conf >= threshold), "judge": judge})
    g = pd.DataFrame(rows)
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "evidence_gate.csv")
    g.to_csv(path, index=False)
    return {"mode": "evidence_gate", "judge": judge, "n": len(g),
            "n_pass": int(g["gate_pass"].sum()), "out": path}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--id-col", default="id")
    ap.add_argument("--judge", default="heuristic", choices=["heuristic", "jev"])
    ap.add_argument("--threshold", type=float, default=0.6)
    a = ap.parse_args()
    print(run(a.input, a.id_col, a.judge, a.threshold))
    print(pd.read_csv(os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes/evidence_gate.csv")).head(12).to_string(index=False))


if __name__ == "__main__":
    main()
