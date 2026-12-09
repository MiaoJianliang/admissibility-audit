"""Mode: two-sample Mendelian randomization (exposure GWAS -> outcome GWAS).

Generates a TwoSampleMR R script from explicit column mappings and runs it.
No dependency on any token-based API: reads local summary statistics.

CLI:
    python -m modes.mr \
        --exposure GWAS_GLGC_LDL --outcome GWAS_ANM_GCST90292553 \
        --exp-map 'snp=rsid,beta=beta,se=se,ea=A1,oa=A2,eaf=eaf,p=pval' \
        --out-map 'snp=rsid,beta=beta,se=se,ea=effect_allele,oa=other_allele,eaf=effect_allele_frequency,p=p_value' \
        --prune-mb 1
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from catalog.catalog import get, resolve  # noqa: E402

TEMPLATE = r'''
suppressMessages({{library(data.table); library(TwoSampleMR)}})
exp <- fread("{exp_path}"); out <- fread("{out_path}")
exp <- exp[pval < {pthr}]
exp <- exp[!is.na({e_snp}) & {e_snp} != "."]
# greedy ~{prune}Mb pruning by (chr,pos) if coordinates available
if (all(c("{e_chr}","{e_pos}") %in% names(exp))) {{
  exp[, chr := {e_chr}]; exp[, pos := as.integer({e_pos})]
  setorder(exp, chr, pos, pval); keep <- logical(nrow(exp)); last <- list()
  for (i in seq_len(nrow(exp))) {{ ch <- exp$chr[i]; p <- exp$pos[i]
    lp <- if (is.null(last[[ch]])) -Inf else last[[ch]]
    if (is.na(p) || p - lp >= {prune}e6) {{ keep[i] <- TRUE; last[[ch]] <- p }} }}
  exp <- exp[keep]
}}
exp_dt <- format_data(as.data.frame(exp), type="exposure",
  snp_col="{e_snp}", beta_col="{e_beta}", se_col="{e_se}",
  effect_allele_col="{e_ea}", other_allele_col="{e_oa}", eaf_col="{e_eaf}", pval_col="{e_p}")
exp_dt$id.exposure <- exp_dt$exposure <- "exposure"
out <- out[{o_snp} %in% exp[[ "{e_snp}" ]]]
out <- out[!duplicated(get("{o_snp}"))]
out_dt <- format_data(as.data.frame(out), type="outcome",
  snp_col="{o_snp}", beta_col="{o_beta}", se_col="{o_se}",
  effect_allele_col="{o_ea}", other_allele_col="{o_oa}", eaf_col="{o_eaf}", pval_col="{o_p}")
out_dt$id.outcome <- out_dt$outcome <- "outcome"
dat <- harmonise_data(exp_dt, out_dt, action=2)
cat("harmonised:", sum(dat$mr_keep), "\n")
res <- mr(dat, method_list=c("mr_ivw","mr_egger_regression","mr_weighted_median"))
print(res); print(mr_pleiotropy_test(dat)); print(mr_heterogeneity(dat))
dir.create(dirname("{out_csv}"), showWarnings=FALSE, recursive=TRUE)
fwrite(res, "{out_csv}")
'''


def _map(s: str) -> dict:
    out = {}
    for kv in s.split(","):
        k, v = kv.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def run(exposure_id, outcome_id, exp_map, out_map, prune_mb=1.0, pthr=5e-8,
        out_csv=None):
    e = get(exposure_id)
    o = get(outcome_id)
    out_csv = out_csv or os.path.expanduser(
        fos.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes/mr_{exposure_id}__{outcome_id}.csv")
    script = TEMPLATE.format(
        exp_path=resolve(e), out_path=resolve(o),
        e_snp=exp_map["snp"], e_beta=exp_map["beta"], e_se=exp_map["se"],
        e_ea=exp_map["ea"], e_oa=exp_map["oa"], e_eaf=exp_map.get("eaf", exp_map["snp"]),
        e_p=exp_map["p"], e_chr=exp_map.get("chr", "chr"), e_pos=exp_map.get("pos", "pos"),
        o_snp=out_map["snp"], o_beta=out_map["beta"], o_se=out_map["se"],
        o_ea=out_map["ea"], o_oa=out_map["oa"], o_eaf=out_map.get("eaf", out_map["snp"]),
        o_p=out_map["p"],
        prune=prune_mb, pthr=pthr, out_csv=out_csv,
    )
    script_path = os.path.expanduser(
        fos.path.join(os.environ.get("DOR_DATA_ROOT", os.path.join(os.getcwd(), "data")), "results/modes/mr_{exposure_id}__{outcome_id}.R")
    os.makedirs(os.path.dirname(script_path), exist_ok=True)
    with open(script_path, "w") as fh:
        fh.write(script)
    subprocess.run(["Rscript", script_path], check=True)
    return {"mode": "mr", "exposure": exposure_id, "outcome": outcome_id,
            "script": script_path, "out_csv": out_csv}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exposure", required=True)
    ap.add_argument("--outcome", required=True)
    ap.add_argument("--exp-map", required=True)
    ap.add_argument("--out-map", required=True)
    ap.add_argument("--prune-mb", type=float, default=1.0)
    a = ap.parse_args()
    print(run(a.exposure, a.outcome, _map(a.exp_map), _map(a.out_map), a.prune_mb))


if __name__ == "__main__":
    main()
