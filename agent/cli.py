"""入口：python -m agent.cli plan|audit|loco|trace"""
import argparse, json, sys
from . import llm, roles, trace
STAGES = ["screen", "audit", "downstream", "report"]
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["plan", "audit", "loco", "trace"])
    ap.add_argument("--module", default="DOR")
    a = ap.parse_args()
    if a.cmd == "plan":
        print(json.dumps(llm.plan({"module": a.module}, STAGES), ensure_ascii=False, indent=2))
    elif a.cmd == "trace":
        rec = trace.write("/tmp/trace.json", params={"module": a.module, "k_min": 3},
                          verdicts_counts={"confirmatory": 74, "exploratory": 186},
                          inputs=[], versions={"panel": "v2", "sd_null": "B200/seed7"})
        print(json.dumps(rec, ensure_ascii=False, indent=2))
    else:
        print(json.dumps({"status": "not_implemented", "cmd": a.cmd,
                          "note": "需接服务器上的 stats/loco 实现"}, ensure_ascii=False))
if __name__ == "__main__":
    main()
