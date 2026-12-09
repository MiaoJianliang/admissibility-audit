#!/usr/bin/env python
"""DOR agent 单一入口：模块 → 审计 → 裁决 → 候选 → trace."""
import argparse, glob, json, os, sys
import numpy as np, pandas as pd
from scipy import stats

TISSUE = {"PUB_GSE193136.csv": "granulosa", "PUB_GSE274832.csv": "granulosa",
          "PUB_GSE286918.csv": "granulosa", "PUB_GSE315266.csv": "blood"}

def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full_like(p, np.nan)
    o = np.argsort(p[ok]); m = ok.sum(); r = p[ok][o]
    qv = np.minimum.accumulate((r * m / np.arange(1, m + 1))[::-1])[::-1]
    tmp = np.empty(m); tmp[o] = np.clip(qv, 0, 1); q[ok] = tmp; return q

def load(root, tissue):
    WANT = {"PUB_GSE193136","PUB_GSE274832","PUB_GSE286918","PUB_GSE315266","PUB_GSE232306"}
    files = sorted(f for f in glob.glob(os.path.join(root, "results/meta_human_limma/_genome/*.csv"))
                   if os.path.basename(f).replace(".csv","") in WANT)
    files = [f for f in files if tissue == "all" or TISSUE.get(os.path.basename(f)) == tissue]
    syms, Z, L = [], [], []
    for f in files:
        d = pd.read_csv(f); d["symbol"] = d["symbol"].astype(str).str.upper()
        d = d.drop_duplicates("symbol").set_index("symbol")
        syms.append(d); L.append(os.path.basename(f))
    genes = sorted(set().union(*[set(d.index) for d in syms]))
    Z = np.full((len(genes), len(syms)), np.nan)
    for j, d in enumerate(syms):
        for i, g in enumerate(genes):
            if g in d.index:
                r = d.loc[g]; p = float(np.clip(r["pval"], 1e-300, 1))
                Z[i, j] = stats.norm.isf(p / 2) * (1 if r["log2FC"] >= 0 else -1)
    return np.array(genes), Z, L

def sd_null(Z, B=30, seed=7):
    rng = np.random.default_rng(seed); k = (~np.isnan(Z)).sum(1); out = {}
    T = np.nansum(Z, 1) / np.sqrt(np.maximum(k, 1))
    for kv in sorted(set(k)):
        sel = k == kv
        if sel.sum() < 20: continue
        sds = []
        for _ in range(B):
            Zp = Z[sel] * rng.choice([-1, 1], size=Z[sel].shape)   # 符号与幅值一起打乱
            sds.append(np.nanstd(np.nansum(Zp, 1) / np.sqrt(kv)))
        out[int(kv)] = float(np.mean(sds))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")))
    ap.add_argument("--tissue", default="all"); ap.add_argument("--k-min", type=int, default=3)
    ap.add_argument("--panel", default="panels/lipid_panel_v2.txt")
    a = ap.parse_args(); root = a.root
    genes, Z, cohorts = load(root, a.tissue)
    STD = set(x.strip().upper() for x in open(os.path.join(root, "results/benchmark/standard_symbols.txt")))
    panel = set(x.strip().upper() for x in open(os.path.join(root, a.panel))) if os.path.exists(os.path.join(root, a.panel)) else set()
    k = (~np.isnan(Z)).sum(1); T = np.nansum(Z, 1) / np.sqrt(np.maximum(k, 1))
    cache = os.path.join(root, "results/benchmark/sd_null_by_k_human5.csv")
    if not os.path.exists(cache):
        sys.exit("缺少冻结的 SD_null 缓存：" + cache)
    cdf = pd.read_csv(cache); sdc = dict(zip(cdf["k"].astype(int), cdf["SD_null"])); sdv = np.array([sdc.get(int(x), np.nan) for x in k]); Tc = T / sdv
    import re as _re
    JUNK2 = _re.compile(r"^(LOC\d|RP[SL]\d+[A-Z]?P\d+|MIR|LINC|SNOR|SCARNA)|(-AS\d+$)|(-P\d+$)|^(AC|AP|AL)\d{4,}")
    std = np.array([(g in STD) and not JUNK2.match(g) for g in genes]); Tc[~std] = np.nan
    q = bh(2 * stats.norm.sf(np.abs(Tc)))
    up = np.nansum(Z > 0, 1); dn = np.nansum(Z < 0, 1)
    dec = np.full(len(genes), "弃权", dtype=object)
    dec[(k >= a.k_min) & (q < 0.05)] = "确证级"
    dec[(k >= a.k_min) & (q >= 0.05) & (q < 0.20) & (np.maximum(up, dn) / np.maximum(k, 1) >= 0.8)] = "探索级"
    dec[(k >= a.k_min) & (np.maximum(up, dn) / np.maximum(k, 1) < 0.8)] = "情境依赖"
    dec[k < a.k_min] = "待验证"
    dec[~std] = "不可判定"
    res = pd.DataFrame(dict(symbol=genes, k=k, up=up, dn=dn, T=T, Z_corr=Tc, q_BH=q,
                            in_panel=[g in panel for g in genes], verdict=dec))
    res = res.sort_values(["q_BH", "T"], na_position="last")
    out = os.path.join(root, "results/agent_run"); os.makedirs(out, exist_ok=True)
    res.to_csv(os.path.join(out, "verdicts.csv"), index=False)
    cand = res[(res.verdict.isin(["确证级", "探索级"])) & res.in_panel]
    cand.to_csv(os.path.join(out, "candidates.csv"), index=False)
    trace = dict(module="DOR", tissue=a.tissue, cohorts=cohorts, k_min=a.k_min,
                 n_genes=int(len(genes)), n_std=int(std.sum()), panel=len(panel),
                 sd_null={str(k0): round(v, 3) for k0, v in sdc.items()},
                 counts={v: int((dec == v).sum()) for v in ["确证级","探索级","情境依赖","待验证","不可判定"]},
                 dependency="cannot_audit" if tissue_missing_gsm() else "ok",
                 panel_source=os.path.basename(a.panel))
    json.dump(trace, open(os.path.join(out, "trace.json"), "w"), ensure_ascii=False, indent=2)
    print(json.dumps(trace, ensure_ascii=False, indent=2))
    print("\n候选（确证/探索 ∩ 面板）:", len(cand))
    print(", ".join(cand.symbol.head(20)))

def tissue_missing_gsm():
    return True  # 当前矩阵列名为内部标签，无 GEO 样本号

if __name__ == "__main__":
    main()
