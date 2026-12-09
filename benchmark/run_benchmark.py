"""AdmissibilityBench-DOR 运行器：打印四类测试摘要。"""
import json, os, sys
import pandas as pd
D = os.path.join(os.path.dirname(__file__), "data")
def load(n): return pd.read_csv(os.path.join(D, n))
out = {}
ev = load("eval_human4_planted.csv")
out["defects"] = {r.defect: round(float(r.rate), 3) for r in ev.itertuples()}
ab = load("ablation_human4.csv")
out["ablation_confirmatory"] = {r.config: int(r._asdict().get("确证级", 0)) for r in ab.itertuples()}
lc = load("loco_two_layer_frozen.csv")
out["loco"] = {"evaluated": int(len(lc)), "stable": int(lc.verdict_stable.sum()),
               "sensitive": int((~lc.verdict_stable).sum()),
               "sensitive_pct": round(100*(~lc.verdict_stable).mean(), 1)}
sd = load("sd_null_by_k_human5.csv")
out["calibration"] = {int(r.k): float(r.SD_null) for r in sd.itertuples()}
if "--json" in sys.argv:
    print(json.dumps(out, ensure_ascii=False, indent=2))
else:
    print("== AdmissibilityBench-DOR ==")
    print("缺陷检出:", out["defects"])
    print("消融（确证级）:", out["ablation_confirmatory"])
    print("队列留一:", out["loco"])
    print("校准:", out["calibration"])
