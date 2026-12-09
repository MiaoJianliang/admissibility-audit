"""Mode: judge_evidence — attach a structured judgment to every evidence row.

Uses the pluggable judge (Jev if configured, else the heuristic baseline). Each
row gets:
  jev_judgment   credibility score in [0,1]
  judge_action   include | flag_conflict | downgrade
  judge_backend  which judge produced it (auditable)

Never fabricates: if the Jev backend is unconfigured it falls back to the
deterministic heuristic and records that in `judge_backend`.

CLI:
    python -m modes.judge_evidence --table results/meta/reliability.csv --backend jev
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from judge.base import get_judge  # noqa: E402
from judge.heuristic import HeuristicJudge  # noqa: E402

CRITERIA = {
    "include": "consistent direction and enough cohorts",
    "flag_conflict": "direction conflict contested or unstable",
    "downgrade": "too few cohorts or high heterogeneity",
}


def _state(row) -> dict:
    res = str(row.get("resolution", ""))
    conflict = bool(row.get("conflict", False)) or res in ("contested", "unstable")
    return {
        "id": str(row.get("id", "")),
        "n_cohorts": row.get("n_cohorts"),
        "meta_z": row.get("meta_z"),
        "conflict": conflict,
        "resolution": res,
        "I2": row.get("I2_proxy", row.get("I2", 0)),
        "loo_stability": row.get("loo_stability"),
        "reliability_class": row.get("reliability_class", ""),
    }


def run(table, out_dir=None, backend="heuristic", out_name="evidence_judged.csv"):
    judge = get_judge(backend)
    used = backend
    df = pd.read_csv(os.path.expanduser(table))
    scores, actions = [], []
    for _, r in df.iterrows():
        st = _state(r)
        try:
            nl = judge.noul(st, "credibility of this cross-cohort evidence, 0..1")
            ch = judge.choice(st, CRITERIA)
        except Exception:  # noqa: BLE001  (Jev unconfigured -> deterministic fallback)
            judge = HeuristicJudge()
            used = "heuristic(fallback)"
            nl = judge.noul(st, "credibility")
            ch = judge.choice(st, CRITERIA)
        scores.append(round(float(nl.get("noul", 0.0)), 3))
        actions.append(ch.get("choice", "include"))
    df["jev_judgment"] = scores
    df["judge_action"] = actions
    df["judge_backend"] = used
    out_dir = os.path.expanduser(out_dir or os.path.join(ROOT, "results", "judge"))
    os.makedirs(out_dir, exist_ok=True)
    p = os.path.join(out_dir, out_name)
    df.to_csv(p, index=False)
    return {"mode": "judge_evidence", "backend": used, "rows": len(df), "out": p}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out-dir")
    ap.add_argument("--backend", default="heuristic", choices=["heuristic", "jev"])
    ap.add_argument("--out-name", default="evidence_judged.csv")
    a = ap.parse_args()
    print(json.dumps(run(a.table, a.out_dir, a.backend, a.out_name), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
