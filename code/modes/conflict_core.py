"""Shared primitives for calibrated cross-cohort direction/conflict analysis.

Motivation (see frameworks/conflict_redesign.md): the original rule was
`conflict = (up>0) & (down>0)`, i.e. the complement of unanimity, whose null
probability is 1 - 2^(1-k).  Measured on the real data the observed conflict rate
matched that null at every k, so the flag carried no information.

This module provides the calibrated replacement:

  * a layer casts a directional vote only with |z| >= Z_VOTE;
  * layers are grouped into effective units (correlated layers = one unit) so a
    study cannot outvote another just by publishing more accessions;
  * disagreement beyond chance is tested with an exact binomial on the
    unit-level up/down split;
  * a disagreement can be *explained* by a declared stratifier (context test),
    which turns it from a warning into a finding.
"""
from __future__ import annotations

import math
import os
from collections import defaultdict

import numpy as np

# ---- knobs (env-overridable, same style as the rest of the framework) ----
Z_VOTE = float(os.environ.get("DOR_Z_VOTE", 1.96))
# a conflict must be REPLICATED: >=MIN_UNITS individually significant units on
# BOTH sides.  m=1 makes any single opposing cohort a conflict and is dominated
# by one-off outliers (79% of two-sided cases in the human branch).
MIN_UNITS = int(os.environ.get("DOR_CONFLICT_MIN_UNITS", 2))
ALPHA = float(os.environ.get("DOR_CONFLICT_ALPHA", 0.05))
CTX_AGREE = float(os.environ.get("DOR_CTX_AGREE", 0.8))
CTX_ALPHA = float(os.environ.get("DOR_CTX_ALPHA", 0.05))
UNIT_CORR = float(os.environ.get("DOR_UNIT_CORR", 0.5))
COLLAPSE_STUDY = os.environ.get("DOR_COLLAPSE_STUDY", "1") != "0"


def min_layers_for(n_layers: int) -> int:
    """Same rule as modes.reliability: a cross-cohort claim needs several layers."""
    override = int(os.environ.get("DOR_MIN_LAYERS", "0"))
    if override > 0:
        return override
    return max(3, int(math.ceil(0.2 * max(int(n_layers), 1))))


def binom_two_sided(a: int, b: int) -> float:
    """Exact two-sided sign-test p for a up vs b down votes (p=0.5)."""
    n = int(a) + int(b)
    if n == 0:
        return 1.0
    d = abs(int(a) - int(b))
    tail = sum(math.comb(n, i) for i in range(n + 1) if abs(i - (n - i)) >= d)
    return min(1.0, tail / (2 ** n))


def study_of(cohort_id: str) -> str:
    """Coarse study key: strip trailing variant digits so sibling accessions from
    one study (e.g. GSE110916..GSE110924, or GSE317094/95/100/185) collapse."""
    cid = str(cohort_id).replace("PUB_", "")
    if not COLLAPSE_STUDY:
        return cid
    import re
    m = re.match(r"(GSE\d+?)(\d{2,})$", cid)
    if m and len(m.group(1)) > 3:
        return m.group(1)
    return cid


def cluster_layers(zmat: np.ndarray, cols: list[str], thresh: float = None):
    """Group layers whose genome-wide signed effects are correlated.

    Returns (col -> cluster_id, n_clusters).  Union-find over pairs with
    |corr| >= thresh, computed on overlapping non-missing entries.
    """
    thresh = UNIT_CORR if thresh is None else thresh
    n = len(cols)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[ry] = rx

    for i in range(n):
        for j in range(i + 1, n):
            a, b = zmat[:, i], zmat[:, j]
            m = ~(np.isnan(a) | np.isnan(b))
            if m.sum() < 50:
                continue
            x, y = a[m], b[m]
            if x.std() == 0 or y.std() == 0:
                continue
            r = float(np.corrcoef(x, y)[0, 1])
            if abs(r) >= thresh:
                union(i, j)
    roots = {}
    out = {}
    for i in range(n):
        r = find(i)
        if r not in roots:
            roots[r] = f"u{len(roots)+1}"
        out[cols[i]] = roots[r]
    return out, len(roots)


def attribute_context(signs_by_stratum: dict, n_perm: int = 200, seed: int = 0):
    """Can a declared stratifier explain a directional split?

    `signs_by_stratum` maps stratum label -> list of signed z of the voting layers
    in that stratum.  The criterion: every stratum agrees internally (>=CTX_AGREE)
    and the strata disagree with each other.  Significance comes from a label
    permutation, so a split that is easy to produce by chance is not accepted.

    Returns (explained: bool, p: float, map_str: str).
    """
    labels = [k for k, v in signs_by_stratum.items() if v]
    if len(labels) < 2:
        return False, 1.0, ""
    obs = _ctx_ok(signs_by_stratum)

    pool = [s for k in labels for s in signs_by_stratum[k]]
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        perm = rng.permutation(len(pool))
        shuffled = {}
        i = 0
        for k in labels:
            m = len(signs_by_stratum[k])
            shuffled[k] = [pool[perm[j]] for j in range(i, i + m)]
            i += m
        if _ctx_ok(shuffled):
            hits += 1
    p = (hits + 1) / (n_perm + 1)
    mapping = ";".join(
        f"{k}={'+' if sum(v) > 0 else '-'}" for k, v in sorted(signs_by_stratum.items()) if v)
    if obs and p < CTX_ALPHA:
        return True, p, mapping
    return False, p, mapping if obs else ""


def _ctx_ok(signs_by_stratum: dict) -> bool:
    dirs = {}
    for k, v in signs_by_stratum.items():
        if not v:
            continue
        pos = sum(1 for s in v if s > 0)
        neg = len(v) - pos
        if max(pos, neg) / len(v) < CTX_AGREE:
            return False
        dirs[k] = 1 if pos > neg else -1
    return len(set(dirs.values())) > 1
