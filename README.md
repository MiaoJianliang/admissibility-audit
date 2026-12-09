# Admissibility audit for cross-cohort transcriptomic claims

Reference implementation of an audit layer for research agents: it decides whether a
cross-cohort claim may be issued, rather than only whether an analysis ran.

The accompanying manuscript is *Auditing admissibility: an agent for cross-cohort
transcriptomic claims in ovarian-reserve research*.

## What the audit does

Five checks are applied in a fixed order, and each failure ends adjudication for that gene:

| # | Check | Failure state |
|---|---|---|
| 1 | Identifier comparability (two-stage symbol validation, analysis scope) | indeterminate |
| 2 | Coverage (k ≥ 3 cohorts) | pending |
| 3 | Independence (distinct GEO series and BioProject; sample-level boundary recorded) | cannot audit (non-blocking) |
| 4 | Rule validity (permutation FPR within 5% ± 2 percentage points) | labels marked provisional |
| 5 | Directional agreement (d = max(n+, n−)/k ≥ 0.8) | context-dependent |

Genes passing the blocking rules receive a **Tier 1** (q < 0.05), **Tier 2** (0.05 ≤ q < 0.20)
or **abstained** (q ≥ 0.20) label, computed with a coverage-specific null calibration frozen
before analysis.

## Repository layout

```
agent/        six contractual roles, constrained planner, demonstration run, contract tests
code/         agent_run.py (single entry point), modes/, and the packaged benchmark copies
benchmark/    defect injection, ablation, leave-one-cohort-out, calibration comparator
skills/       the audit-related skill definitions (SKILL.md units)
docs/         fields.md — the sixteen-field context dictionary
results/      frozen tables behind every number reported in the manuscript
```

## Results in this repository

| File | Contents |
|---|---|
| `results/sd_null_by_k_human5.csv` | frozen calibration table SD_null(k) |
| `results/fpr_by_k.csv` | realised false-positive rate before and after calibration |
| `results/ablation_final.csv` | evidence-state composition with one check removed |
| `results/drop_by_cohort.csv` | leave-one-cohort-out grade changes per cohort |
| `results/threshold_sensitivity.csv` | q-threshold sensitivity |
| `results/passing_effect_sizes.csv` | pooled effect size, 95% CI and I² for the 107 graded results |

The per-identifier verdict table (76,752 rows) is not redistributed. It is derived entirely from
public GEO series and can be regenerated with `code/agent_run.py`; the aggregated tables above
reproduce every number reported in the manuscript.

Key numbers: 76,752 identifiers → 34,006 standard symbols → 8,044 blocking-rule passes →
107 graded results (44 Tier 1, 63 Tier 2); 63 of 107 (58.9%) change grade when one cohort is
removed.

## Quick start

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

# 1) agent layer: contracts, constrained planning, replay
python agent/demo_run.py
python agent/eval_agent.py

# 2) audit from frozen tables
export DOR_DATA_ROOT=$PWD
python code/agent_run.py --k-min 3
```

`DOR_DATA_ROOT` points at the directory that holds `results/`, `catalog/` and any local
matrices. Expression matrices are not redistributed here; they are public GEO series listed
in the manuscript and must be obtained from GEO under its terms.

## Agent layer

Six roles with explicit contracts: planner, retriever, analyst, auditor, reporter,
orchestrator. The planner may only select one of six fixed templates — one per declared task
type — and a template without the audit stage is refused rather than repaired. The reporter
accepts only an audit record carrying a signature, so adjudication cannot be bypassed.

Contract tests report: seven failure codes raised correctly (7/7), two structural ablations
refused (2/2), and identical trace hashes across repeated runs. See `agent/eval_agent.py`.

The language model is not in the decision path: it explains records that deterministic code
has already produced.

## Reproducibility notes

- All stochastic procedures use seed 7; the defect-injection subsample uses seed 11.
- The calibration table is frozen before analysis; subset analyses reuse it unchanged.
- Each run writes a trace containing module, cohorts, parameters, calibration table
  reference, input hashes and result counts.

## Citation

See `CITATION.cff`.

## License

MIT — see `LICENSE`.
