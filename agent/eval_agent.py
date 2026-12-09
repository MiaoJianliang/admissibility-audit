"""Agent-level evaluation: contract failures, role ablation, replay consistency."""
import json, hashlib, copy, sys
sys.path.insert(0, ".")
import roles, planner
from roles import Request, Orchestrator, Analysis, AuditRecord, Verdict, ContractError

CLAIMS=[{"claim_id":"c1","state":"Tier 1"},{"claim_id":"c2","state":"abstained"}]

def run(task="gene_claim", params=None, claims=CLAIMS):
    return Orchestrator().run(Request("t", task, parameters=params or {}), claims)

def expect(code, fn):
    try:
        fn(); return (code, "NOT RAISED")
    except ContractError as e:
        return (code, "pass" if e.code==code else f"wrong code: {e.code}")
    except Exception as e:
        return (code, f"other: {type(e).__name__}")

# ① 七个失败码
tests = {
 "missing_field":      lambda: run("pathway_claim"),
 "needs_confirmation": lambda: run(params={"tolerance_unconfirmed": True}),
 "cannot_audit":       lambda: roles.Auditor()(Analysis(), [], CLAIMS),
 "contract_violation": lambda: roles.Reporter()({"not":"audit"}, "gene_claim", {}),
 "data_integrity":     lambda: run(params={"checksum_mismatch": True}),
 "not_implemented":    lambda: run(params={"unimplemented_check": True}),
 "out_of_scope":       lambda: run("unknown_task"),
}
res1=[expect(c, f) for c,f in tests.items()]

# ② 角色消融
def ablate_sig():
    rec = AuditRecord(verdicts=[Verdict("c1","Tier 1")], checks_run=["coverage"])
    rec.signature = lambda: ""
    return roles.Reporter()(rec, "gene_claim", {})
def ablate_audit_stage():
    saved = copy.deepcopy(planner.TEMPLATES["gene_claim"])
    planner.TEMPLATES["gene_claim"]["stages"] = ["context","analysis","report"]
    try: return run("gene_claim")
    finally: planner.TEMPLATES["gene_claim"] = saved
ablation = [("drop auditor signature", ablate_sig), ("plan without audit stage", ablate_audit_stage)]

res2=[]
for name, fn in ablation:
    try:
        fn(); res2.append((name, "NOT REFUSED"))
    except ContractError as e:
        res2.append((name, f"refused ({e.code})"))

# ③ 重放一致性
h=[]
for _ in range(2):
    rep = run("gene_claim")
    h.append(hashlib.sha256(json.dumps(rep.trace, sort_keys=True).encode()).hexdigest()[:16])
replay = ("identical" if h[0]==h[1] else "diverged", h)

print("① 失败码测试")
for c,s in res1: print(f"   {c:20s} {s}")
print("\n② 角色消融")
for n,s in res2: print(f"   {n:26s} {s}")
print("\n③ 重放:", replay[0], "|", replay[1])
ok1=sum(1 for _,s in res1 if s=="pass")
ok2=sum(1 for _,s in res2 if s.startswith("refused"))
print(f"\n汇总: 失败码 {ok1}/7 | 消融 {ok2}/2 | 重放 {replay[0]}")
json.dump({"failure_codes":res1,"ablation":res2,"replay":replay}, open("eval_agent.json","w"), indent=1)
