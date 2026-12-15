#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""15_leave_one_drug.py — leave-one-drug-out re-estimation of the drug-held-constant pooled
odds of death, per error type (Supplementary Table S18; Manuscript Section 3.5).

Motivation. The paper's cleanest causal statement is that LASA/wrong-drug confusion is the only
error type carrying significant incremental within-drug lethality once fentanyl is set aside
(Mantel-Haenszel OR 1.6, 95% CI 1.2-2.1). One objection is circularity: that the
pooled estimate is carried by the very drug the paper heads with (tranexamic acid), or by any other
single drug. This script re-fits the pooled estimate 19 times, each omitting one drug.

Read-only on the frozen active_comparator.csv (the per-drug 2x2 counts written by 07_advanced.py);
it re-uses that script's Mantel-Haenszel + Robins-Breslow-Greenland estimator verbatim. It does not
touch the FAERS pipeline and cannot perturb any frozen headline number.
Output: leave_one_drug.csv (frozen artifact)
"""
import os, math
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
AC = pd.read_csv(os.path.join(HERE, "active_comparator.csv"))


def _mh(sub):
    """Mantel-Haenszel pooled OR_death with Robins-Breslow-Greenland 95% CI.
    Identical to 07_advanced.py::_mh (same estimator, same rounding)."""
    Rp = Sp = 0.0
    v1 = v2 = v3 = 0.0
    for r in sub.itertuples():
        a, bb, cc, dd = r.n_error_death, r.n_error - r.n_error_death, \
            r.n_noerror_death, r.n_noerror - r.n_noerror_death
        T = a + bb + cc + dd
        if T <= 0:
            continue
        R = a * dd / T
        S = bb * cc / T
        P = (a + dd) / T
        Q = (bb + cc) / T
        Rp += R
        Sp += S
        v1 += P * R
        v2 += P * S + Q * R
        v3 += Q * S
    if Rp <= 0 or Sp <= 0:
        return (None, None, None)
    orr = Rp / Sp
    se = math.sqrt(v1 / (2 * Rp ** 2) + v2 / (2 * Rp * Sp) + v3 / (2 * Sp ** 2))
    return (round(orr, 2), round(orr * math.exp(-1.96 * se), 2), round(orr * math.exp(1.96 * se), 2))


rows = []
# fentanyl is set aside as opioid contamination throughout, matching the manuscript's
# "excluding fentanyl" pooled column in active_comparator_MH.csv
for cat in ["RouteError", "LASA", "DoseError", "TimingOther"]:
    sub = AC[(AC.error_cat == cat) & (AC.drug != "fentanyl")]
    if len(sub) < 2:
        continue
    base_or, base_lo, base_hi = _mh(sub)
    for drug in sorted(sub.drug):
        o, lo, hi = _mh(sub[sub.drug != drug])
        rows.append(dict(
            error_cat=cat, k_drugs_base=len(sub), drug_omitted=drug,
            MH_OR_base=base_or, MH_OR_base_lo=base_lo, MH_OR_base_hi=base_hi,
            MH_OR=o, MH_OR_lo=lo, MH_OR_hi=hi,
            remains_significant=int(lo is not None and lo > 1),
        ))

out = pd.DataFrame(rows)
out.to_csv(os.path.join(HERE, "leave_one_drug.csv"), index=False)

for cat, g in out.groupby("error_cat"):
    b = g.iloc[0]
    n_sig = int(g.remains_significant.sum())
    print(f"{cat}: base {b.MH_OR_base} ({b.MH_OR_base_lo}-{b.MH_OR_base_hi}), k={b.k_drugs_base} | "
          f"leave-one-out range {g.MH_OR.min()}-{g.MH_OR.max()} | "
          f"significant in {n_sig}/{len(g)} fits")
    if n_sig < len(g):
        for r in g[g.remains_significant == 0].itertuples():
            print(f"    loses significance when omitting {r.drug_omitted}: "
                  f"{r.MH_OR} ({r.MH_OR_lo}-{r.MH_OR_hi})")
print(f"\nwrote leave_one_drug.csv ({len(out)} rows)")
