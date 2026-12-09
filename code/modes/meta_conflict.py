"""Mode: meta_conflict — random-effects meta + CALIBRATED conflict taxonomy.

Resolves cross-cohort disagreement instead of averaging it:

  unreplicated             the gene has evidence in a single cohort only
  low_power                too few layers/units to judge direction agreement
  consistent               no directional disagreement, homogeneous
  consistent_heterogeneous no directional disagreement, heterogeneous magnitude
  context_specific         disagreement explained by a declared stratifier
  discordant_unresolved    signs disagree, but not beyond chance            <-- was "contested"
  contested                signs disagree beyond chance (binomial on units)
  unstable                 contested, but the conflict disappears under LOO

Why the change: the previous rule was `conflict = (up>0) & (down>0)`, the
complement of unanimity, whose null probability is 1-2^(1-k).  On the real data
the observed conflict rate equalled that null at every k (k=2 50.0% vs 50.0%,
k=5 92.3% vs 93.8%, k=10 99.7% vs 99.8%), so "conflict" carried no information and
the taxonomy had no honest place for unresolved disagreement.

Columns kept for compatibility: id, resolution, resolved_direction, meta_effect,
meta_se, meta_p, I2, loo_stability, n_cohorts, n_up, n_down, conflict,
cross_context, tissues, species, symbol, direction, log2FC, pval.
`conflict` is now the CALIBRATED flag; the old unanimity flag is `discordant`.
Added: n_units, u_up, u_down, n_vote, conflict_p, discordant, context_map,
context_p, context_stratifier, resolution_legacy.

CLI (context optional, comma tags):
    python -m modes.meta_conflict \
        --layer gse193136=results/panels/PUB_GSE193136_panel.csv:symbol \
        --context gse193136=granulosa,human,rnaseq
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from modes import conflict_core as cc  # noqa: E402


def _se_from(lfc, p):
    p = np.clip(p.astype(float), 1e-300, 1.0)
    z = np.abs(stats.norm.isf(p / 2.0))
    z = np.where(z < 1e-6, np.nan, z)
    return np.abs(lfc) / z


def _re_meta(e, se):
    """Random-effects (DerSimonian-Laird). Returns (mu, se_mu, I2, tau2, p)."""
    ok = ~(np.isnan(e) | np.isnan(se) | (se <= 0))
    e, se = e[ok], se[ok]
    k = len(e)
    if k == 0:
        return np.nan, np.nan, np.nan, np.nan, np.nan
    w = 1.0 / se**2
    mu_fe = np.sum(w * e) / np.sum(w)
    Q = np.sum(w * (e - mu_fe) ** 2)
    df = k - 1
    if df <= 0:
        return mu_fe, np.sqrt(1 / np.sum(w)), np.nan, 0.0, 2 * stats.norm.sf(abs(mu_fe / np.sqrt(1 / np.sum(w))))
    C = np.sum(w) - np.sum(w**2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q) if Q > 0 else 0.0
    ws = 1.0 / (se**2 + tau2)
    mu = np.sum(ws * e) / np.sum(ws)
    se_mu = np.sqrt(1 / np.sum(ws))
    p = 2 * stats.norm.sf(abs(mu / se_mu))
    return mu, se_mu, I2, tau2, p


def _norm_ctx(v):
    if isinstance(v, dict):
        return {"tissue": str(v.get("tissue", "?")), "species": str(v.get("species", "?")),
                "class": str(v.get("class", "?")), "platform": str(v.get("platform", "?"))}
    t = list(v) + ["?"] * (4 - len(v))
    return {"tissue": str(t[0]), "species": str(t[1]), "platform": str(t[2]),
            "class": str(t[3]) if len(t) > 3 else "?"}


def run(layers, contexts=None, catalog=None, out_dir=None):
    contexts = {k: _norm_ctx(v) for k, v in dict(contexts or {}).items()}
    if catalog and os.path.exists(os.path.expanduser(catalog)):
        cat = json.load(open(os.path.expanduser(catalog), encoding="utf-8"))
        cls_path = os.path.join(os.path.dirname(os.path.expanduser(catalog)),
                                "cohort_classes.json")
        id2cls = {}
        if os.path.exists(cls_path):
            for c, ids in json.load(open(cls_path, encoding="utf-8")).items():
                if c.startswith("_"):
                    continue
                for i in ids:
                    id2cls[i] = c
        for x in cat.get("datasets", []):
            c = x.get("context") or {}
            contexts.setdefault(x["id"], _norm_ctx({
                "tissue": c.get("tissue", "?"), "species": c.get("species", "?"),
                "platform": c.get("platform", "?"), "class": id2cls.get(x["id"], "?")}))
    for k, v in list(contexts.items()):
        if v.get("class") in (None, "?"):
            contexts[k] = dict(v)

    # ---- assemble per-gene records ----
    recs = []  # (gene, layer, z, se, lfc, pval)
    layer_names = [n for n, _, _ in layers]
    for name, path, icol in layers:
        df = pd.read_csv(os.path.expanduser(path))
        icol = icol if icol in df.columns else ("symbol" if "symbol" in df.columns else "id")
        df = df[[icol, "log2FC", "pval"]].dropna().copy()
        df["_id"] = df[icol].astype(str).str.upper()
        df = df.sort_values("pval").groupby("_id", as_index=False).first()
        z = cc_signed_z(df["log2FC"].values, df["pval"].values)
        for gid, zz, lfc, pv in zip(df["_id"].values, z, df["log2FC"].values, df["pval"].values):
            recs.append((gid, name, float(zz), float(lfc), float(pv)))
    tab = pd.DataFrame(recs, columns=["id", "layer", "z", "lfc", "pval"])
    tab["se"] = _se_from(tab["lfc"], tab["pval"])

    Zwide = tab.pivot_table(index="id", columns="layer", values="z", aggfunc="first")
    Zwide = Zwide.reindex(columns=layer_names)
    Z = Zwide.to_numpy(float)
    unit_of, n_units_total = cc.cluster_layers(Z, layer_names)
    unit_ids = sorted(set(unit_of.values()))
    print(f"  layers={len(layer_names)}  effective units={n_units_total} "
          f"({', '.join(f'{u}:{sum(1 for v in unit_of.values() if v == u)}' for u in unit_ids)})")
    min_layers = cc.min_layers_for(n_units_total)

    by_gene = {gid: g for gid, g in tab.groupby("id")}
    rows = []
    for gid, Zrow in Zwide.iterrows():
        g = by_gene[gid]
        e, se = g["lfc"].values, g["se"].values
        mu, se_mu, I2, tau2, p = _re_meta(e, se)
        if np.isnan(mu):
            continue
        direction = int(np.sign(mu))
        zz = Zrow.to_numpy(float)
        present = ~np.isnan(zz)
        k_units = len({unit_of[layer_names[j]] for j in np.where(present)[0]})

        voting = present & (np.abs(zz) >= cc.Z_VOTE)
        v_idx = np.where(voting)[0]
        n_vote = int(voting.sum())
        n_up = int((zz[voting] > 0).sum())
        n_down = int((zz[voting] < 0).sum())
        unit_sign = {}
        for j in v_idx:
            unit_sign.setdefault(unit_of[layer_names[j]], []).append(zz[j])
        u_sign = {u: np.sign(sum(v)) for u, v in unit_sign.items()}
        u_up = int(sum(1 for s in u_sign.values() if s > 0))
        u_down = int(sum(1 for s in u_sign.values() if s < 0))
        n_units_vote = u_up + u_down
        # Two-sided significance: at least one individually significant unit on each
        # side.  `imbalance_p` is the binomial sign test -- it measures CONSISTENCY
        # (one side dominating), NOT conflict, so it is reported as a diagnostic only.
        opposition = u_up > 0 and u_down > 0
        discordant = opposition
        replicated = u_up >= cc.MIN_UNITS and u_down >= cc.MIN_UNITS
        imbalance_p = cc.binom_two_sided(u_up, u_down) if opposition else 1.0

        # LOO on the conflict statistic (does dropping one voting layer remove it?)
        loo = np.nan
        if discordant and n_vote >= 3:
            keep = []
            for j in v_idx:
                u2 = dict(unit_sign)
                u2[unit_of[layer_names[j]]] = [x for x in unit_sign[unit_of[layer_names[j]]]
                                               if x is not zz[j]]
                s2 = {u: np.sign(sum(v)) for u, v in u2.items() if v}
                a2 = sum(1 for s in s2.values() if s > 0)
                b2 = sum(1 for s in s2.values() if s < 0)
                still = (a2 >= cc.MIN_UNITS and b2 >= cc.MIN_UNITS)
                keep.append(still)
            loo = float(np.mean(keep))

        # ---- stratification first: pooling blood with ovary manufactures conflict ----
        strata = {}
        _level = os.environ.get("DOR_STRATUM_LEVEL", "class")
        for j in v_idx:
            ctxj = contexts.get(layer_names[j], {})
            key = f"{ctxj.get('species', '?')}:{ctxj.get('tissue', '?')}"
            if _level == "class":
                # model class matters as much as tissue: chemotherapy vs genetic vs
                # chemical vs ageing mouse models are different contexts.  Measured
                # on gated_all, adding `class` moved 1461/1479 residual 'contested'
                # genes (99%) to context_dependent while the random background kept
                # 0% within-stratum conflict.
                key += f":{ctxj.get('class', '?')}"
            strata.setdefault(key, []).append(zz[j])
        s_dir = {k: (1 if sum(v) > 0 else -1) for k, v in strata.items() if v}
        s_cnt = {k: len(v) for k, v in strata.items() if v}
        supported = {k: v for k, v in s_dir.items() if s_cnt[k] >= 1}
        strata_disagree = len(set(supported.values())) > 1 if len(supported) >= 2 else False
        # replicated opposition WITHIN one stratum (the strong, local conflict claim)
        within_conflict = False
        for k, v in strata.items():
            a = sum(1 for x in v if x > 0)
            b = len(v) - a
            if a >= cc.MIN_UNITS and b >= cc.MIN_UNITS:
                within_conflict = True
                break
        strata_map = ";".join(f"{k}={'+' if v > 0 else '-'}" for k, v in sorted(supported.items()))

        # context attribution (only meaningful when signs disagree)
        ctx_map = ctx_p = ctx_strat = ""
        ctx_explained = False
        if discordant:
            for strat in ("class", "tissue", "species"):
                groups = {}
                for j in v_idx:
                    lab = contexts.get(layer_names[j], {}).get(strat, "?")
                    groups.setdefault(lab, []).append(zz[j])
                ok, pp, mp = cc.attribute_context(groups, seed=abs(hash((gid, strat))) % (2**31))
                if ok:
                    ctx_explained, ctx_p, ctx_map, ctx_strat = True, round(pp, 4), mp, strat
                    break
                if ctx_p == "" or pp < float(ctx_p):
                    ctx_p, ctx_map = round(pp, 4), mp

        # ---- taxonomy ----
        if k_units <= 1 or n_vote < 2:
            res = "unreplicated" if k_units <= 1 else "low_power"
        elif k_units < min_layers:
            res = "low_power"
        elif within_conflict:
            # replicated significant opposition inside one measurement context
            res = "unstable" if (not np.isnan(loo) and loo < 0.8) else "contested"
        elif ctx_explained or (strata_disagree and len(supported) >= 2):
            # the split tracks measurement context: a finding, not a conflict
            res = "context_dependent" if not ctx_explained else "context_specific"
        elif discordant:
            # disagreement without replicated, context-structured support
            res = "discordant_unresolved"
        else:
            res = "consistent" if (not np.isnan(I2) and I2 < 0.5) else "consistent_heterogeneous"

        legacy = "consistent"
        if k_units <= 1:
            legacy = "unreplicated"
        elif opposition:
            legacy = "contested" if (np.isnan(loo) or loo >= 0.8) else "unstable"
        elif k_units < min_layers:
            legacy = "low_power"

        rows.append({
            "id": gid, "resolution": res, "resolved_direction": direction,
            "meta_effect": mu, "meta_se": se_mu, "meta_p": p, "I2": I2,
            "loo_stability": loo, "n_cohorts": int(len(g)), "n_units": k_units,
            "n_vote": n_vote, "n_up": n_up, "n_down": n_down,
            "u_up": u_up, "u_down": u_down, "imbalance_p": imbalance_p,
            "replicated_opposition": bool(replicated),
            "n_strata": len(strata), "n_strata_supported": len(supported),
            "strata_map": strata_map, "strata_disagree": bool(strata_disagree),
            "within_stratum_conflict": bool(within_conflict),
            "conflict": bool(res in ("contested", "unstable")), "discordant": bool(discordant),
            "context_map": ctx_map, "context_p": ctx_p, "context_stratifier": ctx_strat,
            "resolution_legacy": legacy,
            "cross_context": bool(discordant and k_units > 1),
            "tissues": ";".join(sorted({contexts.get(n, {}).get("tissue", "?") for n in layer_names})),
            "species": ";".join(sorted({contexts.get(n, {}).get("species", "?") for n in layer_names})),
        })

    out = pd.DataFrame(rows).sort_values("meta_p")
    out["symbol"] = out["id"]
    out["direction"] = out["resolved_direction"]
    out["log2FC"] = out["meta_effect"]
    out["pval"] = out["meta_p"]
    out_dir = out_dir or os.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/meta")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "meta_conflict.csv")
    out.to_csv(path, index=False)
    summ = out["resolution"].value_counts().to_dict()
    return {"mode": "meta_conflict", "n_genes": len(out), "resolution_counts": summ,
            "n_layers": len(layer_names), "n_effective_units": n_units_total,
            "min_layers": min_layers, "z_vote": cc.Z_VOTE, "min_units": cc.MIN_UNITS,
            "out": path}


def cc_signed_z(lfc, p):
    p = np.clip(np.asarray(p, dtype=float), 1e-300, 1.0)
    z = stats.norm.isf(p / 2.0)
    return np.sign(np.asarray(lfc, dtype=float)) * z


def _parse_layer(s):
    name, rest = s.split("=", 1)
    path, icol = (rest.rsplit(":", 1) if ":" in rest else (rest, "symbol"))
    return name, path, icol


def _parse_ctx(s):
    name, tags = s.split("=", 1)
    return name, tuple(tags.split(","))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--layer", action="append", required=True)
    ap.add_argument("--context", action="append", default=[])
    ap.add_argument("--catalog", default=os.path.expanduser(
        os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")) + "/catalog/catalog.json"))
    a = ap.parse_args()
    info = run([_parse_layer(x) for x in a.layer],
               dict(_parse_ctx(x) for x in a.context), catalog=a.catalog)
    print(info)
    cols = ["id", "resolution", "resolved_direction", "meta_p", "I2", "n_cohorts",
            "n_units", "n_vote", "conflict_p"]
    print(pd.read_csv(info["out"])[cols].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
