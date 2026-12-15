#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""16_heterogeneity.py — Stage 16: does the error TYPE modify within-drug lethality?

The manuscript's finding (a) is comparative: LASA/wrong-drug confusion carries the highest
pooled within-drug incremental lethality and is the only error type still significantly
elevated once fentanyl is excluded (Section 3.5, Supplementary Table S7). Reporting four
separately-pooled Mantel-Haenszel estimates and noting which confidence intervals exclude 1
is a difference-in-significance argument; it does not by itself test that the types DIFFER.

This stage supplies the formal test, computed entirely from the already-frozen
`active_comparator.csv` 2x2 cells (no new data, no re-run of the FAERS pipeline):

  Test A (headline) — Cochran Q homogeneity of the four pooled within-drug OR_death.
      Uses exactly the estimator the manuscript reports: the Mantel-Haenszel pooled OR with
      the Robins-Breslow-Greenland standard error, reproduced here from the raw 2x2 cells and
      asserted against the frozen active_comparator_MH.csv. Q = sum_i w_i (ln OR_i - ln OR_bar)^2
      with w_i = 1/SE_i^2; Q ~ chi2 on 3 df under H0 that the four types share one common OR.

  Test B (corroboration) — likelihood-ratio test from a drug-stratified logistic regression
      of death on error-type indicators (type-specific effects) versus a single common
      "any error" effect. Same data, different machinery; reported as a concordance check.
      It is free of Test A's independence assumption but SHARES its no-drug-by-type-interaction
      assumption, so it is a machinery check, not independent confirmation.

  Test C (calibration) — Cochran Q treats the four estimates as independent, but within every drug
      they are contrasted against the SAME error-free referent arm, which correlates them positively.
      We calibrate Q against that dependence by parametric bootstrap of the actual design under H0
      (one common within-drug OR; ONE shared control arm redrawn per drug), 10,000 replicates,
      fixed seed. Under a FIXED-EFFECT null the design makes Q mildly conservative (calibrated p 0.035).
      But the fixed-effect null understates the data: within each error type the per-drug estimates are
      themselves dispersed (DerSimonian-Laird tau 0.24-0.90), and a random-effects null of that size makes
      the nominal Q ANTI-conservative. The conclusion is that the heterogeneity is borderline.

Both are run with fentanyl EXCLUDED, matching the manuscript's headline comparison (the
fentanyl-included pooling is the contaminated one the paper sets aside).

This is a test of reporting-signal heterogeneity, NOT of incidence, risk or causal effect.

Data in : active_comparator.csv, active_comparator_MH.csv (frozen)
Data out: heterogeneity_test.json
"""
import os, json, math
import pandas as pd
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("FAERS_DATA", HERE)
CATS = ["RouteError", "LASA", "DoseError", "TimingOther"]


def mh_rbg(sub):
    """Mantel-Haenszel pooled OR + Robins-Breslow-Greenland SE — identical to 07_advanced.py::_mh."""
    Rp = Sp = 0.0
    v1 = v2 = v3 = 0.0
    for r in sub.itertuples():
        a, bb, cc, dd = r.n_error_death, r.n_error - r.n_error_death, r.n_noerror_death, r.n_noerror - r.n_noerror_death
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
        return None, None
    orr = Rp / Sp
    se = math.sqrt(v1 / (2 * Rp ** 2) + v2 / (2 * Rp * Sp) + v3 / (2 * Sp ** 2))
    return orr, se


def main():
    B = pd.read_csv(os.path.join(OUT, "active_comparator.csv"))
    X = B[B.drug != "fentanyl"].copy()

    # ---- Test A: Cochran Q across the four pooled within-drug OR_death ----
    est = {}
    for c in CATS:
        o, se = mh_rbg(X[X.error_cat == c])
        est[c] = dict(MH_OR=round(o, 2), lo=round(o * math.exp(-1.96 * se), 2),
                      hi=round(o * math.exp(1.96 * se), 2), k_drugs=int((X.error_cat == c).sum()),
                      _ln=math.log(o), _se=se)

    # sanity: the reproduced MH must equal the frozen published values
    MH = pd.read_csv(os.path.join(OUT, "active_comparator_MH.csv")).set_index("error_cat")
    for c in CATS:
        assert abs(est[c]["MH_OR"] - float(MH.loc[c, "MH_OR_death_no_fentanyl"])) < 0.011, \
            f"{c}: reproduced MH {est[c]['MH_OR']} != frozen {MH.loc[c,'MH_OR_death_no_fentanyl']}"

    ln = np.array([est[c]["_ln"] for c in CATS])
    se = np.array([est[c]["_se"] for c in CATS])
    w = 1.0 / se ** 2
    ln_bar = float((w * ln).sum() / w.sum())
    Q = float((w * (ln - ln_bar) ** 2).sum())
    df = len(CATS) - 1
    pQ = float(stats.chi2.sf(Q, df))
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0

    # ---- Test C: calibrate Q against the shared-referent dependence (parametric bootstrap) ----
    # The four type-specific MH estimates are NOT independent: within every drug they are contrasted
    # against the SAME error-free arm (n_noerror / n_noerror_death is identical across the four rows of
    # a drug). Cochran Q assumes independence, so its nominal chi2 reference is not exact here. We
    # calibrate it by simulating the actual design under H0 (one common within-drug OR = the fixed-effect
    # estimate exp(ln_bar)), redrawing ONE shared control arm per drug and the four error arms, and
    # re-deriving Q. Deterministic (fixed seed) so run_all_checks can gate the result.
    rngC = np.random.default_rng(20260720)
    REPS = 10000
    drugs = sorted(X.drug.unique())
    dix = {d: i for i, d in enumerate(drugs)}
    ctrl = X.groupby("drug")[["n_noerror", "n_noerror_death"]].first().loc[drugs]
    n0 = ctrl.n_noerror.values.astype(int)
    d0 = ctrl.n_noerror_death.values.astype(int)
    p0 = np.clip((d0 + 0.5) / (n0 + 1.0), 1e-9, 0.5)          # Haldane-corrected per-drug baseline
    OR0 = math.exp(ln_bar)                                     # H0: one common within-drug OR
    odds0 = p0 / (1 - p0)
    p1 = OR0 * odds0 / (1 + OR0 * odds0)

    def _mh_vec(a, b_, c_, d_):
        T = a + b_ + c_ + d_
        T = np.where(T <= 0, np.nan, T)
        R = a * d_ / T; S = b_ * c_ / T; P = (a + d_) / T; Qc = (b_ + c_) / T
        Rp = np.nansum(R, axis=1); Sp = np.nansum(S, axis=1)
        v1 = np.nansum(P * R, axis=1); v2 = np.nansum(P * S + Qc * R, axis=1); v3 = np.nansum(Qc * S, axis=1)
        return np.log(Rp / Sp), np.sqrt(v1 / (2 * Rp ** 2) + v2 / (2 * Rp * Sp) + v3 / (2 * Sp ** 2))

    cdeath = rngC.binomial(np.repeat(n0[None, :], REPS, axis=0), p0[None, :])   # ONE shared control per drug
    lnS = np.empty((REPS, len(CATS))); seS = np.empty((REPS, len(CATS)))
    for j, c in enumerate(CATS):
        s = X[X.error_cat == c]
        ne = s.n_error.values.astype(int)
        dm = np.array([dix[d] for d in s.drug.values])
        a = rngC.binomial(np.repeat(ne[None, :], REPS, axis=0), p1[dm][None, :])
        lnS[:, j], seS[:, j] = _mh_vec(a, ne[None, :] - a, cdeath[:, dm], n0[dm][None, :] - cdeath[:, dm])
    wS = 1.0 / seS ** 2
    QS = (wS * (lnS - ((wS * lnS).sum(axis=1) / wS.sum(axis=1))[:, None]) ** 2).sum(axis=1)
    QS = QS[np.isfinite(QS)]
    p_cal = float((QS >= Q).mean())
    typeI = float((QS > stats.chi2.ppf(0.95, df)).mean())

    # ---- Test C, nuisance sensitivity: does the calibration depend on how H0 is specified? ----
    # Vary (i) the common null odds ratio and (ii) the continuity correction on the per-drug baseline.
    # If the direction (conservative) survives all of them, the calibration is not an artefact of these choices.
    def _boot(OR_null, eps, seed, reps=4000, tau=0.0, shared=True):
        """H0 bootstrap. tau = SD of a between-drug random effect on the log OR (0 = fixed-effect null).
        shared=False redraws an independent control arm per error type, isolating the referent dependence."""
        rg = np.random.default_rng(seed)
        pb = np.clip((d0 + eps) / (n0 + 2 * eps if eps else n0), 1e-9, 0.5)
        ob = pb / (1 - pb)
        cdb = rg.binomial(np.repeat(n0[None, :], reps, axis=0), pb[None, :]) if shared else None
        u = rg.normal(0.0, tau, size=(reps, len(drugs))) if tau > 0 else np.zeros((reps, len(drugs)))
        lnB = np.empty((reps, len(CATS))); seB = np.empty((reps, len(CATS)))
        for j2, c2 in enumerate(CATS):
            s2 = X[X.error_cat == c2]
            ne2 = s2.n_error.values.astype(int); dm2 = np.array([dix[d] for d in s2.drug.values])
            ORd = OR_null * np.exp(u[:, dm2]); obm = ob[dm2][None, :]
            a2 = rg.binomial(np.repeat(ne2[None, :], reps, axis=0), ORd * obm / (1 + ORd * obm))
            cc2 = cdb[:, dm2] if shared else rg.binomial(np.repeat(n0[dm2][None, :], reps, axis=0), pb[dm2][None, :])
            lnB[:, j2], seB[:, j2] = _mh_vec(a2, ne2[None, :] - a2, cc2, n0[dm2][None, :] - cc2)
        wB = 1.0 / seB ** 2
        QB = (wB * (lnB - ((wB * lnB).sum(axis=1) / wB.sum(axis=1))[:, None]) ** 2).sum(axis=1)
        QB = QB[np.isfinite(QB)]
        return float((QB > stats.chi2.ppf(0.95, df)).mean()), float((QB >= Q).mean())

    # DerSimonian-Laird between-drug tau WITHIN each error type — the dispersion the fixed-effect null ignores
    def _dl_tau(sub):
        y = []; v = []
        for r in sub.itertuples():
            a_, b_, c_, d_ = r.n_error_death + .5, r.n_error - r.n_error_death + .5, \
                             r.n_noerror_death + .5, r.n_noerror - r.n_noerror_death + .5
            y.append(math.log(a_ * d_ / (b_ * c_))); v.append(1 / a_ + 1 / b_ + 1 / c_ + 1 / d_)
        y = np.array(y); v = np.array(v); wv = 1 / v
        mu = (wv * y).sum() / wv.sum(); Qd = float((wv * (y - mu) ** 2).sum()); kk = len(y)
        Cc = wv.sum() - (wv ** 2).sum() / wv.sum()
        return math.sqrt(max(0.0, (Qd - (kk - 1)) / Cc)), Qd, kk - 1
    tau_within = {c: dict(zip(("tau", "Q", "df"), _dl_tau(X[X.error_cat == c]))) for c in CATS}

    _mh_all, _ = mh_rbg(X)
    _grid = []
    for _nm, _or in (("inverse-variance mean (primary)", OR0), ("MH pooled over all error rows", _mh_all),
                     ("unweighted geometric mean", math.exp(float(ln.mean()))), ("exactly 1.0", 1.0)):
        _t, _p = _boot(_or, 0.5, 101 + len(_grid))
        _grid.append(dict(vary="null_OR", setting=_nm, OR_null=round(_or, 3), continuity=0.5,
                          empirical_type_I=round(_t, 4), calibrated_p=round(_p, 4)))
    for _eps in (0.0, 0.5, 1.0):
        _t, _p = _boot(OR0, _eps, 201 + int(_eps * 10))
        _grid.append(dict(vary="continuity_correction", setting=f"eps={_eps}", OR_null=round(OR0, 3),
                          continuity=_eps, empirical_type_I=round(_t, 4), calibrated_p=round(_p, 4)))
    _tmax = max(g["empirical_type_I"] for g in _grid); _pmax = max(g["calibrated_p"] for g in _grid)
    _pmin = min(g["calibrated_p"] for g in _grid); _tmin = min(g["empirical_type_I"] for g in _grid)

    # THE decisive nuisance: between-drug dispersion. A fixed-effect null (tau=0) is NOT what the data look
    # like — within each error type the per-drug estimates are themselves heterogeneous — so we report the
    # random-effects null too, and let it overturn the fixed-effect reading rather than hiding it.
    _tau_grid = []
    for _tau in (0.0, 0.25, 0.5):
        _t, _p = _boot(OR0, 0.5, 301 + int(_tau * 100), tau=_tau)
        _tau_grid.append(dict(tau=_tau, empirical_type_I=round(_t, 4), calibrated_p=round(_p, 4),
                              direction="conservative" if _t < 0.05 else "anti-conservative"))
    # decomposition: how much of the tau=0 conservatism is the shared referent vs the sparse cells?
    _t_sh, _ = _boot(OR0, 0.5, 401, tau=0.0, shared=True)
    _t_in, _ = _boot(OR0, 0.5, 401, tau=0.0, shared=False)

    # ---- Test B: LRT from a drug-stratified logistic regression ----
    pB = LR = None
    try:
        import statsmodels.api as sm
        rows = []
        for d, g in X.groupby("drug"):
            rows.append(dict(drug=d, group="NoError", n=int(g.n_noerror.iloc[0]), deaths=int(g.n_noerror_death.iloc[0])))
            for r in g.itertuples():
                rows.append(dict(drug=d, group=r.error_cat, n=int(r.n_error), deaths=int(r.n_error_death)))
        A = pd.DataFrame(rows)
        rec = []
        for r in A.itertuples():
            rec += [(r.drug, r.group, 1)] * r.deaths + [(r.drug, r.group, 0)] * (r.n - r.deaths)
        D = pd.DataFrame(rec, columns=["drug", "group", "death"])
        D["any_error"] = (D.group != "NoError").astype(int)
        dmd = pd.get_dummies(D.drug, prefix="d", drop_first=True).astype(float)
        dmg = pd.get_dummies(D.group, prefix="g").drop(columns=["g_NoError"]).astype(float)

        # Fit by IRLS (the canonical, deterministic algorithm for a binomial GLM). A quasi-Newton
        # optimiser (BFGS/L-BFGS) does NOT reach the maximum on this design — it stops early and
        # returns a log-likelihood below the true optimum, which biases the likelihood-ratio statistic.
        # We therefore fit by IRLS and guard the fit on TWO independent criteria, so a silently
        # non-converged fit can never enter the manuscript again:
        #   (1) the analytic score (gradient) of the IRLS solution is ~0 — a direct, algorithm-independent
        #       proof of a stationary point. This is the PRIMARY guard.
        #   (2) an independent Newton-Raphson fit reproduces the same log-likelihood.
        # NOTE: the design is quasi-separated — the ephedrine stratum contributes no deaths in
        # either arm, so that drug dummy diverges and statsmodels' Newton arm exhausts maxiter and returns
        # converged=False even though its log-likelihood agrees with IRLS to <1e-8. We therefore do NOT
        # assert on Newton's convergence flag (it cannot be satisfied here); the score-norm criterion (1)
        # is what actually certifies the fit, and the separated dummy does not affect the error-type
        # coefficients or the likelihood-ratio statistic, which is computed on nested models sharing it.
        def fit(Xd):
            Xd = sm.add_constant(Xd, has_constant="add")
            g = sm.GLM(D.death.values, Xd.values, family=sm.families.Binomial()).fit()
            score = float(np.max(np.abs(Xd.values.T @ (D.death.values - np.asarray(g.fittedvalues)))))
            assert score < 1e-6, f"IRLS fit is not at a stationary point (max|score| = {score:.3e})"
            nw = sm.Logit(D.death.values, Xd.values).fit(method="newton", disp=0, maxiter=500)
            assert abs(float(g.llf) - float(nw.llf)) < 1e-6, \
                f"IRLS and Newton disagree on the log-likelihood ({g.llf} vs {nw.llf}) — fit not converged"
            return g

        m_null = fit(pd.concat([dmd, D[["any_error"]].astype(float)], axis=1))
        m_full = fit(pd.concat([dmd, dmg], axis=1))
        LR = float(2 * (m_full.llf - m_null.llf))
        pB = float(stats.chi2.sf(LR, df))
    except Exception as e:  # statsmodels absent or non-convergent — Test A is the headline
        print(f"[note] LRT unavailable ({e}); Cochran Q is the headline test")

    res = {
        "estimand": "Heterogeneity of the drug-held-constant (within-drug) incremental odds of death ACROSS the four "
                    "mutually-exclusive medication-error types, fentanyl excluded. Reporting-signal heterogeneity only "
                    "— not incidence, risk or a causal effect.",
        "why": "Section 3.6 / Table S7 report four separately-pooled MH estimates and note that only LASA remains "
               "significantly elevated. That is a difference-in-significance statement; this stage tests the difference "
               "itself, so finding (a) does not rest on comparing which CIs exclude 1.",
        "fentanyl_excluded": True,
        "pooled_estimates_no_fentanyl": {c: {k: v for k, v in est[c].items() if not k.startswith("_")} for c in CATS},
        "test_A_cochran_Q": {
            "description": "Cochran Q homogeneity of the four MH pooled OR_death (Robins-Breslow-Greenland SEs); "
                           "H0 = the four error types share one common within-drug OR of death.",
            "Q": round(Q, 2), "df": df, "p": round(pQ, 4),
            "I2_percent": round(I2, 1),
            "reject_homogeneity_at_0.05": bool(pQ < 0.05),
        },
        "test_C_shared_referent_calibration": {
            "description": "Cochran Q assumes the four type-specific estimates are independent, but within every "
                           "drug they share the SAME error-free referent arm, which correlates them positively. "
                           "Parametric bootstrap of the actual design under H0 (one common within-drug OR, one "
                           "shared control arm redrawn per drug), 10,000 replicates, fixed seed 20260720.",
            "replicates": int(len(QS)),
            "seed": 20260720,
            "null_mean_Q": round(float(QS.mean()), 2),
            "chi2_df_mean": df,
            "null_Q_95th_percentile": round(float(np.percentile(QS, 95)), 2),
            "chi2_95th_percentile": round(float(stats.chi2.ppf(0.95, df)), 2),
            "empirical_type_I_at_nominal_0.05": round(typeI, 4),
            "calibrated_p": round(p_cal, 4),
            "nominal_chi2_p": round(pQ, 4),
            "direction": "conservative" if typeI < 0.05 else "anti-conservative",
            "note": "CONDITIONAL RESULT — read with 'between_drug_dispersion' below. Under a FIXED-EFFECT null "
                    "(one common within-drug OR for every drug) the design makes the nominal Cochran Q mildly "
                    "conservative and the calibrated p is 0.035 rather than 0.044. That null, however, is not "
                    "what the data look like: within each error type the per-drug estimates are themselves "
                    "dispersed, and under a random-effects null with that dispersion the nominal Q becomes "
                    "ANTI-conservative. The heterogeneity result is therefore borderline, not strengthened.",
            "nuisance_sensitivity": {
                "replicates": 4000,
                "description": "The bootstrap needs two nuisance choices: the common null odds ratio and the "
                               "continuity correction on the per-drug baseline. Both are varied here (4,000 "
                               "replicates each) to show the direction of the calibration does not depend on them.",
                "grid": _grid,
                "empirical_type_I_range": [round(_tmin, 4), round(_tmax, 4)],
                "calibrated_p_range": [round(_pmin, 4), round(_pmax, 4)],
                "type_I_never_exceeds_nominal": bool(_tmax <= 0.05),
                "calibrated_p_never_exceeds_nominal": bool(_pmax <= round(pQ, 4)),
                "scope": "These two nuisances leave the fixed-effect reading intact; the decisive one is "
                         "between-drug dispersion, reported separately below.",
            },
            "referent_dependence_decomposition": {
                "description": "Same fixed-effect null, shared vs independent error-free referent arms. The gap "
                               "is the part of the conservatism actually attributable to the shared referent; "
                               "the remainder is a sparse-cell / Robins-Breslow-Greenland-variance property.",
                "type_I_shared_referent": round(_t_sh, 4),
                "type_I_independent_referents": round(_t_in, 4),
                "attributable_to_shared_referent": round(_t_in - _t_sh, 4),
            },
            "between_drug_dispersion": {
                "replicates": 4000,
                "description": "The fixed-effect null assumes every drug shares one within-drug OR. It does not: "
                               "DerSimonian-Laird between-drug SDs of the per-drug log OR, estimated WITHIN each "
                               "error type from the same frozen 2x2 cells, are given below. Re-running the H0 "
                               "bootstrap with a between-drug random effect of SD tau shows the nominal Cochran Q "
                               "turns anti-conservative well below the observed dispersion.",
                "tau_within_error_type": {c: dict(tau=round(tau_within[c]["tau"], 3),
                                                  Q=round(tau_within[c]["Q"], 2), df=int(tau_within[c]["df"]))
                                          for c in CATS},
                "tau_range_observed": [round(min(tau_within[c]["tau"] for c in CATS), 2),
                                       round(max(tau_within[c]["tau"] for c in CATS), 2)],
                "bootstrap_by_tau": _tau_grid,
                "verdict": "Cochran Q is conservative ONLY under a fixed-effect null; at the dispersion actually "
                           "present it is anti-conservative, so the formal heterogeneity result must be reported "
                           "as borderline and must not be upgraded on the strength of the tau=0 calibration.",
            },
        },
        "test_B_lrt_drug_stratified_logit": None if pB is None else {
            "description": "Likelihood-ratio test, drug-stratified logistic regression (IRLS, cross-checked against Newton-Raphson): type-specific error effects "
                           "vs a single common 'any error' effect.",
            "LR_chi2": round(LR, 2), "df": df, "p": round(pB, 4),
            "reject_at_0.05": bool(pB < 0.05),
        },
        "interpretation": "BORDERLINE. The four error types differ nominally in their within-drug incremental lethality "
                          "(Cochran Q p<0.05, concordant with the LRT), so the error type does modify the odds of death "
                          "beyond a generic error effect. The test licenses the ORDINAL claim that LASA/wrong-drug "
                          "carries the highest clean incremental lethality; it is borderline and does not license a "
                          "precise magnitude, consistent with the paper's signal-not-incidence framing.",
    }
    p = os.path.join(OUT, "heterogeneity_test.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, ensure_ascii=False)

    print("Pooled within-drug OR_death (fentanyl excluded) — reproduced from raw 2x2, asserted vs frozen MH:")
    for c in CATS:
        e = est[c]
        print(f"  {c:12} k={e['k_drugs']:2}  MH_OR={e['MH_OR']:.2f} ({e['lo']:.2f}-{e['hi']:.2f})")
    print(f"\nTest A  Cochran Q = {Q:.2f}, df={df}, p={pQ:.4f}, I2={I2:.1f}%  -> "
          f"{'error type DOES modify within-drug lethality' if pQ < 0.05 else 'homogeneity not rejected'}")
    if pB is not None:
        print(f"Test B  LRT chi2  = {LR:.2f}, df={df}, p={pB:.4f}  (concordance check, no independence assumption)")
    print(f"Test C  shared-referent calibration ({len(QS)} reps): null mean Q={QS.mean():.2f} (chi2 df={df}), "
          f"empirical type-I at .05 = {typeI:.4f} -> nominal Q is {'CONSERVATIVE' if typeI<0.05 else 'anti-conservative'}; "
          f"calibrated p = {p_cal:.4f} (nominal chi2 p = {pQ:.4f})")
    print(f"\nwrote {p}")


if __name__ == "__main__":
    main()
