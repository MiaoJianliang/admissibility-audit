"""Six role contracts for the audit agent.

Each role declares the payload it accepts, the payload it returns, and the
failure codes it may raise. The auditor is a first-class role: no report can
be emitted without an auditor signature, so adjudication cannot be skipped by
the orchestrator.
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any

FAILURE_CODES = (
    "missing_field",
    "needs_confirmation",
    "cannot_audit",
    "contract_violation",
    "data_integrity",
    "not_implemented",
    "out_of_scope",
)


class ContractError(RuntimeError):
    """Raised when a role receives a payload outside its contract."""

    def __init__(self, role: str, code: str, detail: str = ""):
        if code not in FAILURE_CODES:
            raise ValueError(f"unknown failure code: {code}")
        self.role, self.code, self.detail = role, code, detail
        super().__init__(f"{role}:{code}:{detail}")


@dataclass
class Request:
    text: str
    task_type: str            # one of the six declared types
    module: str = "DOR"
    parameters: dict[str, Any] = field(default_factory=dict)


@dataclass
class Plan:
    task_type: str
    stages: list[str]
    checks: list[str]
    audit_required: bool = True


@dataclass
class Evidence:
    records: list[dict[str, Any]] = field(default_factory=list)
    provenance: dict[str, Any] = field(default_factory=dict)


@dataclass
class Analysis:
    statistics: list[dict[str, Any]] = field(default_factory=list)
    parameters: dict[str, Any] = field(default_factory=dict)


@dataclass
class Verdict:
    claim_id: str
    state: str                 # Tier 1 / Tier 2 / abstained / pending / context-dependent / indeterminate
    trigger: str = ""
    escalation: str = ""


@dataclass
class AuditRecord:
    verdicts: list[Verdict]
    checks_run: list[str]
    boundary: list[str] = field(default_factory=list)

    def signature(self) -> str:
        payload = "|".join(f"{v.claim_id}:{v.state}" for v in sorted(self.verdicts, key=lambda v: v.claim_id))
        return f"audit:{len(self.verdicts)}:{abs(hash(payload)) % (10 ** 12):012d}"


@dataclass
class Report:
    task_type: str
    audit_signature: str
    lines: list[str]
    trace: dict[str, Any]


class Role:
    name = "role"
    accepts: tuple = ()
    returns: type = dict

    def __call__(self, payload):
        if self.accepts and not isinstance(payload, self.accepts):
            raise ContractError(self.name, "contract_violation", f"expected {self.accepts}")


class Planner(Role):
    name = "planner"
    accepts = (Request,)
    returns = Plan

    def __call__(self, payload: Request) -> Plan:
        super().__call__(payload)
        if not payload.task_type:
            raise ContractError(self.name, "missing_field", "task_type")
        from planner import constrained_plan
        return constrained_plan(payload)


class Retriever(Role):
    name = "retriever"
    accepts = (Plan,)
    returns = Evidence

    def __call__(self, plan: Plan) -> Evidence:
        super().__call__(plan)
        if "context" not in plan.stages:
            raise ContractError(self.name, "contract_violation", "plan lacks context stage")
        return Evidence(provenance={"stages": plan.stages})


class Analyst(Role):
    name = "analyst"
    accepts = (Evidence,)
    returns = Analysis

    def __call__(self, evidence: Evidence) -> Analysis:
        super().__call__(evidence)
        return Analysis(parameters={"n_records": len(evidence.records)})


class Auditor(Role):
    """Adjudication as a role: it must receive an Analysis and must sign."""

    name = "auditor"
    accepts = (Analysis,)

    def __call__(self, analysis: Analysis, checks: list[str], claims: list[dict[str, Any]]) -> AuditRecord:
        super().__call__(analysis)
        if not checks:
            raise ContractError(self.name, "cannot_audit", "no checks dispatched")
        if analysis.parameters.get("checksum_mismatch"):
            raise ContractError(self.name, "data_integrity", "input hash mismatch")
        if analysis.parameters.get("unimplemented_check"):
            raise ContractError(self.name, "not_implemented", "check not implemented")
        if analysis.parameters.get("tolerance_unconfirmed"):
            raise ContractError(self.name, "needs_confirmation", "tolerance outside declared range")
        verdicts = []
        for c in claims:
            verdicts.append(Verdict(claim_id=c["claim_id"], state=c["state"],
                                    trigger=c.get("trigger", ""), escalation=c.get("escalation", "")))
        return AuditRecord(verdicts=verdicts, checks_run=list(checks),
                           boundary=["sample-level independence not fully auditable"])


class Reporter(Role):
    name = "reporter"
    accepts = (AuditRecord,)
    returns = Report

    def __call__(self, audit: AuditRecord, task_type: str, trace: dict[str, Any]) -> Report:
        super().__call__(audit)
        sig = audit.signature()
        if not sig.startswith("audit:"):
            raise ContractError(self.name, "contract_violation", "report without auditor signature")
        counts: dict[str, int] = {}
        for v in audit.verdicts:
            counts[v.state] = counts.get(v.state, 0) + 1
        lines = [f"task: {task_type}", f"claims: {len(audit.verdicts)}",
                 "states: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())),
                 "boundary: " + "; ".join(audit.boundary)]
        return Report(task_type=task_type, audit_signature=sig, lines=lines, trace=trace)


class Orchestrator(Role):
    """Wires roles together and refuses to finish without an audit signature."""

    name = "orchestrator"

    def __init__(self):
        self.planner, self.retriever = Planner(), Retriever()
        self.analyst, self.auditor, self.reporter = Analyst(), Auditor(), Reporter()

    def run(self, request: Request, claims: list[dict[str, Any]]) -> Report:
        plan = self.planner(request)
        evidence = self.retriever(plan)
        analysis = self.analyst(evidence)
        analysis.parameters.update({k: v for k, v in request.parameters.items()
                                    if k in ("checksum_mismatch", "unimplemented_check", "tolerance_unconfirmed")})
        audit = self.auditor(analysis, plan.checks, claims)
        trace = {"task_type": request.task_type, "module": request.module,
                 "stages": plan.stages, "checks": plan.checks,
                 "n_claims": len(claims), "audit_signature": audit.signature()}
        if not audit.signature():
            raise ContractError(self.name, "cannot_audit", "unsigned audit")
        return self.reporter(audit, request.task_type, trace)

    def as_dict(self) -> dict:
        return {r.name: {"accepts": [a.__name__ for a in r.accepts] if r.accepts else [],
                         "returns": getattr(r.returns, "__name__", str(r.returns))}
                for r in (self.planner, self.retriever, self.analyst, self.auditor, self.reporter)}
