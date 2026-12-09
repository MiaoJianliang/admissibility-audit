"""Constrained planner.

The planner may not invent stages. For each declared task type it selects one
of six fixed templates, and every template contains the audit stage: a plan
without audit is refused rather than repaired.
"""
from __future__ import annotations

from roles import Plan, Request, ContractError

BASE_STAGES = ["context", "analysis", "audit", "report"]

CHECKS = {
    "namespace": "identifier comparability",
    "coverage": "number of cohorts measuring the gene",
    "independence": "distinct series and BioProject",
    "rule": "permutation false-positive rate of the merging rule",
    "conflict": "directional agreement d >= 0.8",
}

TEMPLATES: dict[str, dict] = {
    "cohort_admission": {"stages": ["context", "audit", "report"],
                         "checks": ["namespace", "independence"]},
    "gene_claim":       {"stages": BASE_STAGES,
                         "checks": ["namespace", "coverage", "independence", "rule", "conflict"]},
    "pathway_claim":    {"stages": BASE_STAGES,
                         "checks": ["namespace", "coverage", "independence"]},
    "transfer":         {"stages": BASE_STAGES,
                         "checks": ["namespace", "coverage", "independence", "rule", "conflict"]},
    "description":      {"stages": ["context", "audit", "report"],
                         "checks": ["coverage"]},
    "report":           {"stages": ["context", "audit", "report"],
                         "checks": ["coverage"]},
}


def constrained_plan(request: Request) -> Plan:
    t = request.task_type
    if t not in TEMPLATES:
        raise ContractError("planner", "out_of_scope", f"unknown task type: {t}")
    spec = TEMPLATES[t]
    stages = list(spec["stages"])
    if "audit" not in stages:
        raise ContractError("planner", "contract_violation", "template lacks audit stage")
    if request.parameters.get("background_gene_set") is None and t == "pathway_claim":
        raise ContractError("planner", "missing_field", "background_gene_set")
    return Plan(task_type=t, stages=stages, checks=list(spec["checks"]), audit_required=True)


def describe() -> dict:
    return {k: {"stages": v["stages"], "checks": v["checks"]} for k, v in TEMPLATES.items()}
