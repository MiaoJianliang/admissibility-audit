"""End-to-end demonstration of the six-role audit agent."""
import json, sys
sys.path.insert(0, ".")
from roles import Request, Orchestrator, ContractError
from planner import describe

CLAIMS = [
    {"claim_id": "GSE193136:NR1H4", "state": "Tier 2", "trigger": "q=0.065", "escalation": "add cohorts"},
    {"claim_id": "GSE315266:CYP19A1", "state": "context-dependent", "trigger": "d=0.60", "escalation": "stratified analysis"},
    {"claim_id": "GSE232306:TMEM97", "state": "abstained", "trigger": "q=0.397", "escalation": "report as null"},
]

def run(task_type, params=None):
    orch = Orchestrator()
    req = Request(text="demo", task_type=task_type, parameters=params or {})
    try:
        rep = orch.run(req, CLAIMS)
        print(f"\n=== {task_type} ===")
        for line in rep.lines: print("  " + line)
        print("  stages:", rep.trace["stages"], "| checks:", rep.trace["checks"])
        return rep
    except ContractError as e:
        print(f"\n=== {task_type} ===\n  refused: {e.code} ({e.detail})")
        return None

if __name__ == "__main__":
    print("templates:")
    for k, v in describe().items():
        print(f"  {k:16s} stages={v['stages']} checks={v['checks']}")
    rep = run("gene_claim")
    run("cohort_admission")
    run("pathway_claim")                       # 缺背景基因集 → 拒绝
    run("pathway_claim", {"background_gene_set": "lipid_gold"})
    run("unknown_task")                        # 越界 → 拒绝
    if rep:
        json.dump({"trace": rep.trace, "lines": rep.lines, "signature": rep.audit_signature},
                  open("demo_trace.json", "w"), indent=1)
        print("\ntrace 已写入 demo_trace.json | 审计签名:", rep.audit_signature)
