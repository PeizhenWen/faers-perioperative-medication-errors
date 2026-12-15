#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 6: secondary analyses on the established main cohort (narrow perioperative x primary suspect,
after the indication filter). All five use only fields already parsed from the source files:
  A. Confusion-pair map (LASA mechanism): panel drugs co-reported on LASA reports, with the
     reporting case-fatality proportion of each pair.
  B. Seriousness ladder (beyond death): a composite serious outcome from the full OUTC ladder
     (DE/LT/HO/DS/CA/RI), giving ROR_serious per drug x error type within the ME report space
     (same collider handling as death) plus a mean ordinal severity.
  C. Reporter-type stratification (occp_cod): health-professional versus consumer share for each
     fatal / LASA signal, supporting the fentanyl de-confounding.
  D. Paediatric subgroup: error signals among reports with age < 18.
  E. Geographic de-confounding (reporter_country): US versus ex-US share for wrong-route fentanyl
     against the tranexamic-acid and LASA signals.
Deduplication, typing, the perioperative definition, the 2x2 machinery and the indication filter are
reused from 02b via importlib, so every definition is identical.
Outputs: confusion_pairs.csv, severity_gradient.csv, reporter_strata.csv,
                     pediatric_signals.csv, geography_opioids.csv, deepening_summary.json
"""
import os, sys, json, glob, importlib.util, math
import numpy as np, pandas as pd
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = HERE
spec = importlib.util.spec_from_file_location("b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)
DP = b.DRUG_PANEL; CATS = b.CATS
AGE_FACT = {"YR":1,"":1,"NAN":1,"MON":1/12,"WK":1/52,"DY":1/365,"DEC":10,"HR":1/8760}
SERIOUS = {"DE","LT","HO","DS","CA","RI"}           # FAERS serious-outcome ladder
SEV_RANK = {"DE":5,"LT":4,"DS":3,"CA":3,"RI":2,"HO":2,"OT":1}  # approximate ordinal severity
HCP = {"MD","PH","HP","RN","OT"}                    # health professionals (incl. other); CN=consumer, LW=lawyer

def main():
    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted); kp = set(keep["primaryid"]); N = len(kp)
    for df in (drug, reac, outc): df["primaryid"] = b.to_int(df["primaryid"])
    drug = drug[drug.primaryid.isin(kp)]; reac = reac[reac.primaryid.isin(kp)]; outc = outc[outc.primaryid.isin(kp)]

    # outcome sets
    death = set(outc[outc.outc_cod == "DE"]["primaryid"]) & kp
    serious = set(outc[outc.outc_cod.isin(SERIOUS)]["primaryid"]) & kp
    # highest ordinal severity per report
    outc["sev"] = outc.outc_cod.map(SEV_RANK).fillna(1)
    pid_sev = outc.groupby("primaryid")["sev"].max().to_dict()

    # mutually-exclusive error categories
    reac["cat"] = reac["pt"].str.upper().map(b.CLEAN_PT2CAT); rc = reac.dropna(subset=["cat"])
    pca = rc.groupby("primaryid")["cat"].apply(set).to_dict()
    pce = {p: sorted(cs, key=lambda c: b.CAT_PRIORITY[c])[0] for p, cs in pca.items()}
    excl = {c: set(p for p, cc in pce.items() if cc == c) for c in CATS}
    ME = set(pca.keys())

    # main cohort (narrow perioperative x primary suspect, after the indication filter)
    dps = drug[drug.role_cod == "PS"]
    pid_ps = {d: set(dps[dps.drug == d]["primaryid"]) & kp for d in DP}
    periop = set(p for p, g in dps.groupby("primaryid")
                 if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist())) & kp
    abuse = b.load_abuse_pids(kp); periop -= abuse
    pid_ps = {d: pid_ps[d] - abuse for d in DP}
    MAIN = {d: pid_ps[d] & periop for d in DP}

    # covariate maps
    ag = pd.to_numeric(keep["age"], errors="coerce")
    fac = keep["age_cod"].fillna("YR").str.upper().map(AGE_FACT).fillna(1)
    age_years = (ag * fac).clip(0, 120)
    pid_age = dict(zip(keep["primaryid"], age_years))
    pid_occp = dict(zip(keep["primaryid"], keep["occp_cod"].fillna("")))
    pid_ctry = dict(zip(keep["primaryid"], keep["reporter_country"].fillna("")))

    def stat_out(combo, outset):
        """2x2 ROR for outcome versus non-outcome within the ME report space."""
        n = len(combo); nn = len(combo & outset); ref = ME - combo
        a, bb, cc, dd = nn, n - nn, len(ref & outset), len(ref) - len(ref & outset)
        s = b.stats2x2(a, bb, cc, dd)
        return n, nn, s

    # ---------- A. Confusion-pair map (panel drugs co-reported on LASA reports) ----------
    lasa_all = excl["LASA"]                                   # all LASA-category reports
    panel_pids = set().union(*MAIN.values())                  # any panel drug in the main cohort
    lasa_periop = lasa_all & (panel_pids | set().union(*pid_ps.values()))  # panel-related LASA reports
    drug_by_pid = drug[drug.primaryid.isin(lasa_periop)].groupby("primaryid")["drug"].apply(lambda s: sorted(set(s)))
    pair_ct, pair_death = Counter(), Counter()
    for pid, lst in drug_by_pid.items():
        if len(lst) >= 2:
            for i in range(len(lst)):
                for j in range(i + 1, len(lst)):
                    k = tuple(sorted((lst[i], lst[j]))); pair_ct[k] += 1
                    if pid in death: pair_death[k] += 1
    rowsA = [dict(drug_a=k[0], drug_b=k[1], n_reports=c, n_death=pair_death[k],
                  cfr=round(pair_death[k] / c, 3)) for k, c in pair_ct.items()]
    A = pd.DataFrame(rowsA).sort_values("n_reports", ascending=False)
    A.to_csv(os.path.join(OUT, "confusion_pairs.csv"), index=False)

    # ---------- B. Seriousness ladder (ROR_serious + mean ordinal severity) ----------
    rowsB = []
    for d in DP:
        for c in CATS:
            combo = MAIN[d] & excl[c]
            if len(combo) < 3: continue
            n, ndd, sD = stat_out(combo, death)
            _, nse, sS = stat_out(combo, serious)
            sevs = [pid_sev.get(p, 1) for p in combo]
            rowsB.append(dict(drug=d, error_cat=c, n_reports=n,
                              n_serious=nse, frac_serious=round(nse / n, 3),
                              ROR_serious=round(sS["ROR"], 2), ROR_serious_lo=round(sS["ROR_lo"], 2),
                              ROR_serious_hi=round(sS["ROR_hi"], 2), chi2_p_serious=b.chi2_p(sS["chi2"]),
                              n_death=ndd, ROR_death=round(sD["ROR"], 2),
                              mean_severity=round(float(np.mean(sevs)), 2)))
    B = pd.DataFrame(rowsB)
    if len(B):
        B["p_BH_serious"] = b.bh(B["chi2_p_serious"].values)
        B["signal_serious"] = ((B.ROR_serious_lo > 1) & (B.n_serious >= 3) & (B.p_BH_serious < 0.05)).astype(int)
    B.to_csv(os.path.join(OUT, "severity_gradient.csv"), index=False)

    # ---------- C. Reporter-type stratification (health professional vs consumer) ----------
    dsig = pd.read_csv(os.path.join(OUT, "death_signals_stage2.csv"))
    keyset = list(dsig[dsig.signal_death == 1][["drug", "error_cat"]].itertuples(index=False, name=None))
    rowsC = []
    for d, c in keyset:
        combo = MAIN[d] & excl[c]
        occs = [pid_occp.get(p, "") for p in combo]
        hcp = sum(1 for o in occs if o in HCP); cons = sum(1 for o in occs if o == "CN")
        law = sum(1 for o in occs if o == "LW"); unk = sum(1 for o in occs if o == "" or o == "NA")
        n = len(combo)
        rowsC.append(dict(drug=d, error_cat=c, n_reports=n,
                          pct_HCP=round(100 * hcp / n, 1), pct_consumer=round(100 * cons / n, 1),
                          pct_lawyer=round(100 * law / n, 1), pct_unknown=round(100 * unk / n, 1)))
    C = pd.DataFrame(rowsC)
    C.to_csv(os.path.join(OUT, "reporter_strata.csv"), index=False)

    # ---------- D. Paediatric subgroup (age < 18) ----------
    ped = set(p for p, a in pid_age.items() if pd.notna(a) and a < 18)
    adult = set(p for p, a in pid_age.items() if pd.notna(a) and a >= 18)
    rowsD = []
    for grp, gset, gname in [(ped, ped, "pediatric<18"), (adult, adult, "adult>=18")]:
        MEg = ME & gset
        for d in DP:
            for c in CATS:
                combo = MAIN[d] & excl[c] & gset
                n = len(combo)
                if n < 3: continue
                E = excl[c] & gset
                Dd = MAIN[d] & gset
                a = n; bb = len(Dd) - a; cc = len(E) - a; dd = len(gset) - a - bb - cc
                s = b.stats2x2(a, bb, cc, dd)
                rowsD.append(dict(subgroup=gname, drug=d, error_cat=c, n_reports=n,
                                  ROR=round(s["ROR"], 2), ROR_lo=round(s["ROR_lo"], 2),
                                  IC025=round(s["IC025"], 2), chi2_p=b.chi2_p(s["chi2"])))
    D = pd.DataFrame(rowsD)
    if len(D):
        D["p_BH"] = D.groupby("subgroup")["chi2_p"].transform(lambda x: b.bh(x.values))
        D["signal"] = ((D.ROR_lo > 1) & (D.n_reports >= 3) & (D.IC025 > 0) & (D.p_BH < 0.05)).astype(int)
    D.to_csv(os.path.join(OUT, "pediatric_signals.csv"), index=False)

    # ---------- E. Geographic de-confounding (wrong-route fentanyl vs the clean signals) ----------
    def geo(d, c):
        combo = MAIN[d] & excl[c]; n = len(combo)
        us = sum(1 for p in combo if pid_ctry.get(p, "") == "US")
        ages = [pid_age.get(p) for p in combo if pd.notna(pid_age.get(p))]
        cons = sum(1 for p in combo if pid_occp.get(p, "") == "CN")
        return dict(drug=d, error_cat=c, n_reports=n, pct_US=round(100 * us / n, 1),
                    pct_consumer=round(100 * cons / n, 1),
                    median_age=round(float(np.median(ages)), 0) if ages else None,
                    n_death=len(combo & death), cfr=round(len(combo & death) / n, 3))
    rowsE = [geo(d, c) for d, c in [("fentanyl", "RouteError"), ("fentanyl", "DoseError"),
             ("tranexamic acid", "RouteError"), ("tranexamic acid", "LASA"),
             ("rocuronium", "LASA"), ("vecuronium", "LASA"), ("bupivacaine", "RouteError")]]
    E = pd.DataFrame(rowsE)
    E.to_csv(os.path.join(OUT, "geography_opioids.csv"), index=False)

    # ---------- summary ----------
    summ = {
        "confusion_pairs_total": int(A.n_reports.sum()) if len(A) else 0,
        "confusion_pairs_distinct": int(len(A)),
        "top_confusion_pairs": A.head(8).to_dict("records") if len(A) else [],
        "severity_signals_serious": int(B.signal_serious.sum()) if "signal_serious" in B else 0,
        "pediatric_signals": int(D[D.subgroup == "pediatric<18"].signal.sum()) if len(D) and "signal" in D else 0,
        "fentanyl_route_pct_US": float(E[(E.drug == "fentanyl") & (E.error_cat == "RouteError")]["pct_US"].iloc[0]),
        "fentanyl_route_pct_consumer": float(E[(E.drug == "fentanyl") & (E.error_cat == "RouteError")]["pct_consumer"].iloc[0]),
        "txa_route_pct_US": float(E[(E.drug == "tranexamic acid") & (E.error_cat == "RouteError")]["pct_US"].iloc[0]),
    }
    json.dump(summ, open(os.path.join(OUT, "deepening_summary.json"), "w"), ensure_ascii=False, indent=2)

    print("=== A. confusion pairs (top) ==="); print(A.head(12).to_string(index=False))
    print("\n=== B. serious-outcome signals (top by ROR_serious) ===")
    print(B[B.signal_serious == 1].sort_values("ROR_serious", ascending=False)
          [["drug", "error_cat", "n_reports", "frac_serious", "ROR_serious", "mean_severity", "ROR_death"]].head(12).to_string(index=False))
    print("\n=== C. reporter-type strata (fatal signals) ===")
    print(C.sort_values("pct_HCP", ascending=False).to_string(index=False))
    print("\n=== D. paediatric signals (<18, BH-significant) ===")
    if len(D): print(D[(D.subgroup == "pediatric<18") & (D.signal == 1)].sort_values("ROR", ascending=False)
                     [["drug", "error_cat", "n_reports", "ROR", "ROR_lo", "IC025"]].to_string(index=False))
    print("\n=== E. geographic / reporter de-confounding ==="); print(E.to_string(index=False))
    print("\nsummary:", json.dumps(summ, ensure_ascii=False)[:400])

if __name__ == "__main__":
    main()
