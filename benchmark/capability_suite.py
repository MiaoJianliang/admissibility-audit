"""Capability & automation suite (Axis A of the methods paper).

Runs the end-to-end DOR pipeline on real data and records reproducible capability
metrics + a one-command transcript:

  T1 end-to-end   : curated mouse cohorts -> selection -> cohort_meta -> report -> figures
  T2 scale        : all governed DOR cohorts
  T3 coverage     : catalog modalities / datasets the pipeline can drive

Outputs results/evaluation/CAPABILITY.md + CAPABILITY.json.

Run:  python benchmark/capability_suite.py
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

PROJ = os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data"))
sys.path.insert(0, PROJ)
from modes import cohort_meta, figure_report, report  # noqa: E402

OUT = os.path.join(PROJ, "results", "evaluation")


def timed(label, fn, *a, **k):
    t0 = time.time()
    res = fn(*a, **k)
    dt = time.time() - t0
    print(f"  [{dt:6.1f}s] {label}")
    return res, dt


def _curated_mouse():
    base = json.load(open(os.path.join(PROJ, "catalog", "cohort_classes.json"), encoding="utf-8"))
    return [i for k, v in base.items() if (not k.startswith("_") and k != "human_disease") for i in v]


def _all_governed():
    fp = os.path.join(PROJ, "catalog", "final_dor_set.csv")
    ids = [l.split(",")[0].strip() for l in open(fp, encoding="utf-8") if l.split(",")[0].strip()]
    return [x for x in ids if x.lower() != "id"]


def _counts(meta_dir):
    import pandas as pd
    rel = pd.read_csv(os.path.join(meta_dir, "reliability.csv"))
    return rel["reliability_class"].value_counts().to_dict()


def _coverage():
    cat = json.load(open(os.path.join(PROJ, "catalog", "catalog.json"), encoding="utf-8"))["datasets"]
    from collections import Counter
    return dict(Counter(d.get("modality") for d in cat)), len(cat)


def main():
    os.makedirs(OUT, exist_ok=True)
    res = {"tasks": [], "coverage": {}}

    # T1 end-to-end on curated mouse cohorts
    print("T1 end-to-end (curated mouse)")
    dd = os.path.join(PROJ, "results", "meta_capability")
    ids = _curated_mouse()
    info, t1 = timed("cohort_meta", cohort_meta.run, datasets=ids, out_dir=dd, n_perm=500)
    _, t1b = timed("figures", figure_report.run, dd, os.path.join(PROJ, "results", "figures_capability"))
    _, t1c = timed("report", report.run,
                   os.path.join(PROJ, "results", "REPORT_capability.md"), 25, "capability", dd)
    res["tasks"].append({
        "id": "T1_end_to_end", "request": "DOR: produce a graded cross-cohort evidence table",
        "datasets_selected": len(ids), "cohorts_analyzed": info.get("n_cohorts"),
        "classes": info.get("reliability", {}).get("class_counts", {}),
        "seconds": round(t1 + t1b + t1c, 1), "status": "ok" if info.get("status") == "ok" else info.get("status"),
    })

    # T2 scale on all governed DOR cohorts
    print("T2 scale (all governed DOR)")
    dd2 = os.path.join(PROJ, "results", "meta_capability_all")
    ids2 = _all_governed()
    info2, t2 = timed("cohort_meta(all)", cohort_meta.run, datasets=ids2, out_dir=dd2, n_perm=500)
    res["tasks"].append({
        "id": "T2_scale", "datasets_selected": len(ids2),
        "cohorts_analyzed": info2.get("n_cohorts"), "seconds": round(t2, 1),
        "status": "ok" if info2.get("status") == "ok" else info2.get("status"),
    })

    # T3 coverage
    mods, n = _coverage()
    res["coverage"] = {"catalog_datasets": n, "modalities": mods}
    res["tasks"].append({"id": "T3_coverage", "modalities": sorted(mods.keys()),
                         "status": "ok"})

    json.dump(res, open(os.path.join(OUT, "CAPABILITY.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)

    L = ["# Capability & automation suite", "",
         "End-to-end runs on real DOR data (deterministic; no manual plumbing).", ""]
    for tk in res["tasks"]:
        if tk["id"] == "T3_coverage":
            L.append(f"- **T3 coverage** — {tk['modalities']}")
        else:
            L.append(f"- **{tk['id']}** — datasets={tk['datasets_selected']}, "
                     f"cohorts={tk.get('cohorts_analyzed')}, {tk['seconds']}s, status={tk['status']}")
    L += ["", f"Catalog: {res['coverage']['catalog_datasets']} datasets across "
              f"{len(res['coverage']['modalities'])} modalities.", "",
          "_All outputs exploratory._"]
    open(os.path.join(OUT, "CAPABILITY.md"), "w", encoding="utf-8").write("\n".join(L))
    print(json.dumps(res, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
