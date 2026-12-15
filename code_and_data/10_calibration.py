#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""10_calibration.py — empirical-null calibration of the fatal signals (Efron 2004; Schuemie 2014).
Tests whether ROR_death carries systematic error, using the study's own data.

Method: for each drug×error-type combination we form the z-score z = log(ROR_death)/SE (SE from the 95% CI).
Under the theoretical null z~N(0,1). Following Efron's empirical-null idea, we estimate the null centre and
spread robustly from the bulk of the 68 combinations (median centre; IQR-based SD, which trims the true-positive
tail), EXCLUDING all four fentanyl combinations (both fentanyl fatal signals set aside plus the two non-signal
fentanyl cells), i.e. the null is fit on the 64 non-fentanyl combinations. If the empirical null departs from N(0,1) there is
systematic error; we then recompute each candidate signal's p-value against the empirical null and re-apply
Benjamini-Hochberg. We also calibrate the drug-held-constant within-drug OR_death (baseline-removed scale,
whose null should sit at 1) as an independent validation.
Outputs: calibration_summary.json (consumed by the manuscript, run_all_checks.py and figureS2.py)."""
import os, json
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))

def znull(df, ror, lo, hi, drop_fentanyl=True):
    d = df.copy()
    d["se"] = (np.log(d[hi]) - np.log(d[lo])) / (2 * 1.96)
    d = d[np.isfinite(d["se"]) & (d["se"] > 0)].copy()
    d["z"] = np.log(d[ror].clip(1e-3)) / d["se"]
    base = d[d["drug"] != "fentanyl"] if drop_fentanyl else d
    med = float(np.median(base["z"]))
    q1, q3 = np.quantile(base["z"], [0.25, 0.75]); sd = float((q3 - q1) / (2 * 0.6745))
    return d, med, sd, int(len(base))

def main():
    out = {}
    # ---- primary: raw ROR_death (headline estimand) ----
    dth = pd.read_csv(os.path.join(HERE, "death_signals_stage2.csv"))
    d, c0, s0, nfit = znull(dth, "ROR_death", "ROR_death_lo", "ROR_death_hi")
    s0e = max(s0, 1.0)  # never claim less spread than the theoretical null
    out["rordeath_empirical_null"] = dict(center=round(c0, 3), sd=round(s0, 3), sd_used=round(s0e, 3),
                                          n_total=int(len(d)), n_null_fit=nfit)
    cred = d[(d.signal_death == 1) & (d.drug != "fentanyl")].copy()
    cred["p_cal"] = cred["z"].apply(lambda x: 2 * stats.norm.sf(abs((x - c0) / s0e)))
    cred["q_cal"] = multipletests(cred["p_cal"], method="fdr_bh")[1]
    cred["survives"] = (cred["q_cal"] < 0.05).astype(int)
    out["credible_calibrated"] = [dict(drug=r.drug, error_cat=r.error_cat, ROR_death=round(float(r.ROR_death), 2),
        z=round(float(r.z), 2), q_cal=round(float(r.q_cal), 4), survives=int(r.survives))
        for r in cred.sort_values("ROR_death", ascending=False).itertuples()]
    out["n_credible"] = int(len(cred)); out["n_survive"] = int(cred["survives"].sum())
    # ---- sensitivity: FDR family = ALL non-fentanyl cells, not the already-selected candidate subset ----
    # The headline re-applies Benjamini-Hochberg within the 11 signals that the (uncalibrated) primary rule
    # had already selected, i.e. FDR control conditional on selection. The stricter, selection-free family is
    # every non-fentanyl combination with a computable z (the same 64 the empirical null is fitted on).
    allc = d[d["drug"] != "fentanyl"].copy()
    allc["p_cal"] = allc["z"].apply(lambda x: 2 * stats.norm.sf(abs((x - c0) / s0e)))
    allc["q_all"] = multipletests(allc["p_cal"], method="fdr_bh")[1]
    q05_all = allc[allc.q_all < 0.05]                       # every cell reaching q<0.05, candidate or not
    surv_all = allc[(allc.signal_death == 1) & (allc.q_all < 0.05)]
    out["calibrated_bh_over_all_cells"] = dict(
        family_size=int(len(allc)),
        note="Benjamini-Hochberg re-applied over ALL non-fentanyl combinations with a computable z-score "
             "(selection-free family) rather than within the 11 already-selected candidate signals.",
        n_credible=int(len(cred)), n_survive=int(len(surv_all)),
        n_q05_all_cells=int(len(q05_all)),
        no_new_discovery=bool(len(q05_all) == len(surv_all)),
        survivors=sorted(f"{r.drug}·{r.error_cat}" for r in surv_all.itertuples()))
    # ---- secondary validation: within-drug OR_death (baseline-removed; null should sit at 1) ----
    ac = pd.read_csv(os.path.join(HERE, "active_comparator.csv"))
    _, wc, ws, wfit = znull(ac, "OR_death_error", "lo", "hi")
    out["withindrug_empirical_null"] = dict(center=round(wc, 3), sd=round(ws, 3), n_null_fit=wfit)
    json.dump(out, open(os.path.join(HERE, "calibration_summary.json"), "w"), ensure_ascii=False, indent=2)

    print(f"RAW ROR_death empirical null: centre={c0:.2f} sd={s0:.2f} (theoretical N(0,1))")
    print(f"WITHIN-DRUG empirical null:  centre={wc:.2f} sd={ws:.2f}  (should sit near 0 on the baseline-removed scale)")
    print(f"\n{out['n_survive']}/{out['n_credible']} candidate fatal signals survive empirical-null calibration + BH:")
    for r in out["credible_calibrated"]:
        print(f"  {r['drug']:15}{r['error_cat']:11} ROR_death={r['ROR_death']:6.2f} q_cal={r['q_cal']:.4f} {'SURVIVES' if r['survives'] else 'not'}")

if __name__ == "__main__":
    main()
