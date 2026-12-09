"""Cohort quality gate -- an explicit, auditable admission filter for meta layers.

Motivation
----------
`final_dor_set.csv` is built by title keyword matching (`filter_dor.py`).  That is
cheap but admits three classes of layer that silently corrupt every downstream
reliability number:

  * indication drift -- a hair-follicle / melanoma / tumour-immunology study whose
    title happens to contain an ovarian keyword;
  * wrong tissue     -- a study whose *matrix* is liver (or similar) although the
    series title is about ovarian insufficiency;
  * structural defect -- annotation columns (e.g. `Length`) parsed as samples, a
    single-sample arm, or a truncated matrix (~2.5k genes instead of ~25k).

Instead of deleting rows from the master set (which destroys provenance and makes
the "naive vs gated" comparison impossible), the gate lives in one reviewable JSON
file and is applied at meta time.  Every exclusion carries a reason string, so the
audit trail is regenerable.

Config: catalog/cohort_gate.json
  {
    "exclude":          { "<id>": "<reason>" },
    "low_coverage":     { "<id>": "<note>" },
    "drop_arm_columns": { "<id>": ["Length", ...] }
  }

CLI:  python -m modes.cohort_gate report
"""
from __future__ import annotations

import csv
import json
import os
import sys

PROJ = os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data"))
CONFIG = os.path.join(PROJ, "catalog", "cohort_gate.json")
REPORT = os.path.join(PROJ, "catalog", "cohort_gate_report.csv")


def load() -> dict:
    if not os.path.exists(CONFIG):
        return {"exclude": {}, "low_coverage": {}, "drop_arm_columns": {}}
    d = json.load(open(CONFIG, encoding="utf-8"))
    for k in ("exclude", "low_coverage", "drop_arm_columns"):
        d.setdefault(k, {})
    return d


def excluded_ids() -> set[str]:
    return {k for k in load()["exclude"] if not k.startswith("_")}


def is_excluded(cid: str) -> bool:
    return cid in excluded_ids()


def gate_ids(ids) -> list[str]:
    """Drop excluded cohorts, preserving order."""
    ex = excluded_ids()
    return [i for i in ids if i not in ex]


def clean_arms(cid: str, case_cols: list[str], ctrl_cols: list[str]):
    """Remove leaked annotation columns from both arms."""
    drop = {str(c).strip().lower() for c in load()["drop_arm_columns"].get(cid, [])}
    if not drop:
        return case_cols, ctrl_cols
    f = lambda cols: [c for c in cols if str(c).strip().lower() not in drop]
    return f(case_cols), f(ctrl_cols)


def coverage_note(cid: str) -> str | None:
    return load()["low_coverage"].get(cid)


def report() -> dict:
    cfg = load()
    g = json.load(open(os.path.join(PROJ, "catalog", "groups_inferred.json"),
                       encoding="utf-8"))
    cat = {d["id"]: d for d in json.load(open(os.path.join(PROJ, "catalog", "catalog.json"),
                                              encoding="utf-8"))["datasets"]}
    dor = [l.split(",")[0].strip() for l in
           open(os.path.join(PROJ, "catalog", "final_dor_set.csv"), encoding="utf-8")
           if l.split(",")[0].strip()]
    rows = []
    for cid in dor:
        v = g.get(cid)
        if not v or not v.get("case") or not v.get("control"):
            continue
        f = os.path.join(PROJ, "data", "processed", "rnaseq", cid, "matrix.tsv")
        n_genes = sum(1 for _ in open(f, encoding="utf-8")) - 1 if os.path.exists(f) else 0
        rows.append({
            "id": cid,
            "gate": "excluded" if cid in cfg["exclude"] else
                    ("low_coverage" if cid in cfg["low_coverage"] else "admitted"),
            "reason": cfg["exclude"].get(cid, cfg["low_coverage"].get(cid, "")),
            "n_genes": n_genes,
            "leak_fixed": ";".join(cfg["drop_arm_columns"].get(cid, [])),
            "title": (cat.get(cid, {}).get("name") or "")[:80],
        })
    with open(REPORT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    c = Counter(r["gate"] for r in rows)
    print(f"layers considered: {len(rows)}")
    print(f"  admitted     : {c['admitted']}")
    print(f"  low_coverage : {c['low_coverage']} (kept, flagged)")
    print(f"  excluded     : {c['excluded']}")
    for r in rows:
        if r["gate"] == "excluded":
            print(f"    - {r['id']:22s} {r['reason']}")
    print(f"\nwrote {REPORT}")
    return dict(c)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "report":
        report()
    else:
        print(__doc__)
