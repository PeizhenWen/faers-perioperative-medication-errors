#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""run_all_checks.py — offline reproducer / consistency gate.
Asserts the headline numbers of the manuscript & supplement against the FROZEN result files (a curated,
deliberately extensive list - not a proof that no uncovered number exists).
Read-only on canonical CSVs (never overwrites ground truth); no network.
Usage: python run_all_checks.py   (CSVs must be in this dir, or set FAERS_DATA=/path/to/results)
Exit 0 = all pass; exit 1 = any mismatch; exit 2 = frozen CSVs not found; exit 3 = the number of checks
that ran differs from EXPECTED_CHECKS (a missing artifact, or a check added without updating the
constant), so neither a partial run nor an unreviewed edit can masquerade as a pass."""
import os, sys, json, math
import pandas as pd
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CANDS = [os.environ.get("FAERS_DATA"), HERE,
         os.path.join(HERE, "..", "..", "..", "results"),
         os.path.join(HERE, "..", "..", "..", "..", "results")]
DATA = next((d for d in CANDS if d and os.path.exists(os.path.join(d, "signals_stage2.csv"))), None)
if not DATA:
    print("FATAL: cannot locate frozen result CSVs (signals_stage2.csv). Set FAERS_DATA."); sys.exit(2)
print(f"[data] {os.path.abspath(DATA)}\n")

sig  = pd.read_csv(os.path.join(DATA, "signals_stage2.csv"))
dth  = pd.read_csv(os.path.join(DATA, "death_signals_stage2.csv"))
tr   = pd.read_csv(os.path.join(DATA, "trends_stage2.csv"))
lg   = pd.read_csv(os.path.join(DATA, "logistic_death_stage2.csv"))
flow = json.load(open(os.path.join(DATA, "flow_counts.json")))
dp   = json.load(open(os.path.join(DATA, "decision_points.json")))

FAILS = []; N = 0
def check(label, claimed, actual, tol=0):
    global N; N += 1
    if isinstance(claimed, str):
        ok = (actual is not None) and (str(actual) == claimed)
    else:
        ok = (actual is not None) and (abs(float(actual) - float(claimed)) <= tol)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}: manuscript={claimed} data={actual}")
    if not ok: FAILS.append(label)

def cell(df, drug, cat, col, key_drug="drug", key_cat="error_cat"):
    r = df[(df[key_drug]==drug) & (df[key_cat]==cat)]
    return None if r.empty else float(r.iloc[0][col])

print("== 3.1 Reports (flow_counts + decision_points) ==")
check("dedup cases N", 17223614, flow["deduped_cases_N"])
check("death reports", 1485690, flow["death_reports"])
check("ME report space", 918917, flow["ME_report_space"])
check("panel-PS any route", 119035, flow["panel_PS_anyroute"])
check("narrow perioperative cohort", 39258, flow["panel_PS_perioperative"])
check("abuse/intentional reports excluded", 3705, dp["abuse_excluded_panel"])
check("fatal % (8.6)", 8.6, round(100*flow["death_reports"]/flow["deduped_cases_N"],1), tol=0.05)
check("ME % (5.3)", 5.3, round(100*flow["ME_report_space"]/flow["deduped_cases_N"],1), tol=0.05)
check("narrow % of panel-PS (33.0)", 33.0, round(100*flow["panel_PS_perioperative"]/flow["panel_PS_anyroute"],1), tol=0.05)
check("PTs retained (42)", 42, dp["decision3_error_taxonomy"]["clean_PTs_kept"])

print("\n== 3.3 Disproportionality (signals_stage2; ROR) ==")
check("total signals (34)", 34, int(sig.signal.sum()))
lasa = sig[sig.error_cat=="LASA"]
check("LASA signals /drugs (19)", 19, int(lasa.signal.sum()))
check("LASA median ROR among signals (14.5)", 14.5, round(lasa[lasa.signal==1].ROR.median(),1), tol=0.15)
check("wrong-route signals (9)", 9, int(sig[sig.error_cat=="RouteError"].signal.sum()))
check("dosing signals (1)", 1, int(sig[sig.error_cat=="DoseError"].signal.sum()))
check("timing/other signals (5)", 5, int(sig[sig.error_cat=="TimingOther"].signal.sum()))
# Figure 2d plots the LASA forest only for drugs with >=3 LASA reports; the legend discloses "20 of 26".
check("Figure 2d: panel drugs with >=3 LASA reports (20 of 26)", 20, int((lasa.a>=3).sum()))
check("Figure 2d: panel drugs total in the LASA column (26)", 26, len(lasa))
check("wrong-route median ROR among signals (5.4)", 5.4,
      round(sig[(sig.error_cat=="RouteError")&(sig.signal==1)].ROR.median(),1), tol=0.15)
# LASA ROR values cited in Results 3.3 / Abstract
for d,v in [("vecuronium",125.21),("phenylephrine",92.70),("ephedrine",70.61),("norepinephrine",61.36),
            ("etomidate",59.18),("tranexamic acid",55.88),("atracurium",55.24),("neostigmine",35.79),
            ("succinylcholine",14.47),("cisatracurium",14.02),("rocuronium",12.54),("epinephrine",8.56)]:
    check(f"ROR {d}·LASA", v, cell(sig,d,"LASA","ROR"), tol=0.05)
check("ROR fentanyl·wrong-route (28.19)", 28.19, cell(sig,"fentanyl","RouteError","ROR"), tol=0.05)
check("ROR tranexamic·wrong-route (26.62)", 26.62, cell(sig,"tranexamic acid","RouteError","ROR"), tol=0.05)

print("\n== 3.4 Fatal signals (death_signals + logistic); story re-centred on LASA + neuraxial TXA ==")
check("fatal signals (13)", 13, int(dth.signal_death.sum()))
check("LASA fatal signals (7)", 7, int(dth[(dth.error_cat=="LASA")&(dth.signal_death==1)].shape[0]))
check("route+LASA fatal signals (10 of 13)", 10,
      int(dth[(dth.error_cat.isin(["LASA","RouteError"]))&(dth.signal_death==1)].shape[0]))
# reconciliation: 2 fentanyl fatal signals (both set aside) + 11 candidate = 13
_fent = int(dth[(dth.drug=="fentanyl")&(dth.signal_death==1)].shape[0])
check("fentanyl fatal signals both set aside (2)", 2, _fent)
check("credible (non-fentanyl) fatal signals (11)", 11, int(dth.signal_death.sum()) - _fent)
# clean, candidate fatal signals (ROR_death, stored 2dp)
for d,c,v in [("ropivacaine","LASA",26.39),("vecuronium","LASA",20.10),("tranexamic acid","LASA",10.19),
              ("fentanyl","DoseError",9.31),("lidocaine","LASA",7.65),("rocuronium","LASA",7.28),
              ("tranexamic acid","RouteError",6.93),("norepinephrine","DoseError",5.60),
              ("bupivacaine","RouteError",5.28),("bupivacaine","LASA",4.85),
              ("epinephrine","LASA",3.08),("epinephrine","DoseError",2.26)]:
    check(f"ROR_death {d}·{c}", v, cell(dth,d,c,"ROR_death"), tol=0.05)
# intrathecal/wrong-route tranexamic acid — the headline clean fatal signal
txr = dth[(dth.drug=="tranexamic acid")&(dth.error_cat=="RouteError")].iloc[0]
check("TXA·wrong-route n_death (13)", 13, int(txr.n_death))
check("TXA·wrong-route n_reports (79)", 79, int(txr.n_reports))
check("TXA·wrong-route adj OR (5.47)", 5.47, round(float(cell(lg,"tranexamic acid","RouteError","adj_OR")),2), tol=0.05)
check("TXA·LASA adj OR (9.71)", 9.71, round(float(cell(lg,"tranexamic acid","LASA","adj_OR")),2), tol=0.05)
check("vecuronium·LASA adj OR (26.68)", 26.68, round(float(cell(lg,"vecuronium","LASA","adj_OR")),2), tol=0.05)
# fentanyl·wrong-route — reported but FLAGGED as likely opioid-overdose contamination (not interpreted)
fr = dth[(dth.drug=="fentanyl")&(dth.error_cat=="RouteError")].iloc[0]
check("fentanyl·route ROR_death (204.75) [flagged]", 204.75, round(float(fr.ROR_death),2), tol=0.05)
check("fentanyl·route n_death (225) [flagged]", 225, int(fr.n_death))
check("fentanyl·route n_reports (264) [flagged]", 264, int(fr.n_reports))
check("fentanyl·route CFR (85.2%) [flagged]", 85.2, round(100*float(fr.reporting_case_fatality),1), tol=0.1)
check("fentanyl·route adj OR (210.05) [flagged]", 210.05, round(float(cell(lg,"fentanyl","RouteError","adj_OR")),2), tol=0.1)

print("\n== 3.2 Trends (trends_stage2, per100k 2013 vs 2024; FAERS-wide) ==")
def per100k(cat, yr):
    r = tr[(tr.error_cat==cat)&(tr.year==yr)]
    return None if r.empty else round(float(r.iloc[0].per100k),0)
check("DoseError 2013 (~2160)", 2162.6, per100k("DoseError",2013), tol=1)
check("DoseError 2024 (~5490)", 5490.4, per100k("DoseError",2024), tol=1)
check("TimingOther 2013 (~320)", 315.7, per100k("TimingOther",2013), tol=1)
check("TimingOther 2024 (~1050)", 1050.3, per100k("TimingOther",2024), tol=1)
check("RouteError 2013 (~780)", 778.9, per100k("RouteError",2013), tol=1)
check("RouteError 2024 (~315)", 315.0, per100k("RouteError",2024), tol=1)

print("\n== 3.5 Concordance / sensitivity (multi-condition) ==")
check("main narrow-PS signals (34)", 34, flow["conditions_signals"]["main_narrowPS"])
check("broad-route signals (33)", 33, flow["conditions_signals"]["sensRoute_broadPS"])
check("primary+secondary signals (31)", 31, flow["conditions_signals"]["sensRole_narrowPSSS"])

print("\n== 3.6 Mechanism: confusion pairs + severity + active comparator ==")
try:
    cp = pd.read_csv(os.path.join(DATA, "confusion_pairs.csv"))
    sv = pd.read_csv(os.path.join(DATA, "severity_gradient.csv"))
    mh = pd.read_csv(os.path.join(DATA, "active_comparator_MH.csv"))
    def pair(a, b, col="n_reports"):
        r = cp[((cp.drug_a == a) & (cp.drug_b == b)) | ((cp.drug_a == b) & (cp.drug_b == a))]
        return None if r.empty else float(r.iloc[0][col])
    check("confusion epinephrine↔lidocaine (21)", 21, pair("epinephrine", "lidocaine"))
    check("confusion bupivacaine↔TXA n (12)", 12, pair("bupivacaine", "tranexamic acid"))
    check("confusion bupivacaine↔TXA deaths (4)", 4, pair("bupivacaine", "tranexamic acid", "n_death"))
    check("serious-outcome signals (43)", 43, int(sv.signal_serious.sum()))
    _fatalset = set(zip(dth[dth.signal_death == 1].drug, dth[dth.signal_death == 1].error_cat))
    _snf = sv[(sv.n_reports >= 10) & (sv.signal_serious == 1)
              & ~sv.apply(lambda r: (r.drug, r.error_cat) in _fatalset, axis=1)]
    check("serious-not-fatal combinations, ≥10 reports (22)", 22, len(_snf))
    nl = sv[(sv.drug == "norepinephrine") & (sv.error_cat == "LASA")].iloc[0]
    check("norepinephrine·LASA ROR_serious (18.59)", 18.59, round(float(nl.ROR_serious), 2), tol=0.05)
    check("norepinephrine·LASA ROR_death (0.33)", 0.33, round(float(nl.ROR_death), 2), tol=0.02)
    def mhor(c, col="MH_OR_death"): return float(mh[mh.error_cat == c].iloc[0][col])
    check("active-comparator MH-OR wrong-route ALL (4.0)", 4.03, round(mhor("RouteError"), 2), tol=0.005)
    check("active-comparator MH-OR wrong-route EXCL-FENTANYL (1.1)", 1.07, round(mhor("RouteError", "MH_OR_death_no_fentanyl"), 2), tol=0.005)
    check("active-comparator MH-OR LASA excl-fentanyl (1.6)", 1.58, round(mhor("LASA", "MH_OR_death_no_fentanyl"), 2), tol=0.005)
    check("active-comparator MH-OR dosing (1.0)", 1.00, round(mhor("DoseError"), 2), tol=0.005)
    check("active-comparator MH-OR dosing EXCL-FENTANYL (1.1) [Table 1 de-prioritisation]", 1.13, round(mhor("DoseError", "MH_OR_death_no_fentanyl"), 2), tol=0.005)
    # RBG 95% CIs for the pooled MH ORs (Supplementary Table S7; Results 3.6 / Abstract / Discussion)
    check("MH-OR wrong-route ALL CI lo (3.3)", 3.33, round(mhor("RouteError", "MH_OR_death_lo"), 2), tol=0.005)
    check("MH-OR wrong-route ALL CI hi (4.9)", 4.89, round(mhor("RouteError", "MH_OR_death_hi"), 2), tol=0.005)
    check("MH-OR wrong-route EXCL-FENT CI lo (0.8)", 0.76, round(mhor("RouteError", "MH_OR_death_no_fentanyl_lo"), 2), tol=0.005)
    check("MH-OR wrong-route EXCL-FENT CI hi (1.5)", 1.50, round(mhor("RouteError", "MH_OR_death_no_fentanyl_hi"), 2), tol=0.005)
    check("MH-OR LASA EXCL-FENT CI lo (1.2)", 1.17, round(mhor("LASA", "MH_OR_death_no_fentanyl_lo"), 2), tol=0.005)
    check("MH-OR LASA EXCL-FENT CI hi (2.1)", 2.13, round(mhor("LASA", "MH_OR_death_no_fentanyl_hi"), 2), tol=0.005)
    check("MH-OR dosing ALL CI lo (0.8)", 0.76, round(mhor("DoseError", "MH_OR_death_lo"), 2), tol=0.005)
    check("MH-OR dosing EXCL-FENT CI lo (0.8)", 0.83, round(mhor("DoseError", "MH_OR_death_no_fentanyl_lo"), 2), tol=0.005)
    check("MH-OR dosing EXCL-FENT CI hi (1.5)", 1.52, round(mhor("DoseError", "MH_OR_death_no_fentanyl_hi"), 2), tol=0.005)
    check("MH-OR timing EXCL-FENT (0.8)", 0.78, round(mhor("TimingOther", "MH_OR_death_no_fentanyl"), 2), tol=0.005)
    check("MH-OR timing EXCL-FENT CI lo (0.5)", 0.53, round(mhor("TimingOther", "MH_OR_death_no_fentanyl_lo"), 2), tol=0.005)
    check("MH-OR timing EXCL-FENT CI hi (1.2)", 1.16, round(mhor("TimingOther", "MH_OR_death_no_fentanyl_hi"), 2), tol=0.005)
except FileNotFoundError as e:
    print(f"  [SKIP] mechanism CSVs not found ({e})")

print("\n== 3.7 De-confounding: provenance + indication + time + LT-no-death ==")
try:
    pv = pd.read_csv(os.path.join(DATA, "provenance_strata.csv"))
    ip = pd.read_csv(os.path.join(DATA, "indication_profile.csv"))
    ltn = pd.read_csv(os.path.join(DATA, "lt_without_death.csv"))
    adv = json.load(open(os.path.join(DATA, "advanced_summary.json")))
    def prov(d, c, st, col="ROR_death"):
        r = pv[(pv.drug == d) & (pv.error_cat == c) & (pv.stratum == st)]
        return None if r.empty else float(r.iloc[0][col])
    check("fentanyl·route ROR_death US (692.9)", 692.91, prov("fentanyl", "RouteError", "US"), tol=0.2)
    check("fentanyl·route ROR_death ex-US (8.0)", 8.03, prov("fentanyl", "RouteError", "exUS"), tol=0.05)
    check("TXA·route ROR_death US (3.4)", 3.37, prov("tranexamic acid", "RouteError", "US"), tol=0.05)
    check("TXA·route ROR_death ex-US (8.0)", 8.02, prov("tranexamic acid", "RouteError", "exUS"), tol=0.05)
    def indi(d, c): return float(ip[(ip.drug == d) & (ip.error_cat == c)].iloc[0].pct_perioperative_indication)
    check("fentanyl·route perioperative-indication % (2.7)", 2.7, indi("fentanyl", "RouteError"), tol=0.1)
    check("TXA·route perioperative-indication % (40.5)", 40.5, indi("tranexamic acid", "RouteError"), tol=0.1)
    def ltnd(d, c): return float(ltn[(ltn.drug == d) & (ltn.error_cat == c)].iloc[0].ROR_LT_nodeath)
    check("TXA·route LT-no-death ROR (62.9)", 62.87, ltnd("tranexamic acid", "RouteError"), tol=0.2)
    check("fentanyl·route LT-no-death ROR (16.5)", 16.47, ltnd("fentanyl", "RouteError"), tol=0.1)
    check("fentanyl·route deaths frac 2016-2019 (0.64)", 0.644, adv["fentanyl_route_deaths_frac_2016_2019"], tol=0.01)
except FileNotFoundError as e:
    print(f"  [SKIP] de-confounding CSVs not found ({e})")

print("\n== 3.8 Robustness: vibration + E-values ==")
try:
    rob = json.load(open(os.path.join(DATA, "robustness_summary.json")))
    evc = pd.read_csv(os.path.join(DATA, "evalues.csv"))
    for k in ["tranexamic acid·RouteError", "tranexamic acid·LASA", "rocuronium·LASA", "vecuronium·LASA"]:
        check(f"vibration {k} signal in 100% specs", 100, rob["vibration"][k]["pct_specs_signal"])
    ev = evc[(evc.drug == "tranexamic acid") & (evc.error_cat == "RouteError")].iloc[0]
    check("E-value TXA·route point (10.4)", 10.4, round(float(ev.E_value_point), 1), tol=0.1)
    cred = evc[evc.drug != "fentanyl"]  # candidate signals: both fentanyl set aside
    check("E-value credible-range min point (4.7)", 4.7, round(float(cred.E_value_point.min()), 1), tol=0.05)
    check("E-value credible-range max point (52.9)", 52.9, round(float(cred.E_value_point.max()), 1), tol=0.05)
    ly = pd.read_csv(os.path.join(DATA, "leave_one_year.csv"))
    check("leave-one-year: all 4 headline signals remain signals in every fit", 4, int(ly.all_remain_signal.sum()))
    check("leave-one-year headline targets (4)", 4, len(ly))
    check("leave-one-year fits per signal (13, omitting 2013-2025 in turn)", 13, int(ly.n_fits.min()))
    check("leave-one-year fit count identical across signals (13)", 13, int(ly.n_fits.max()))
except FileNotFoundError as e:
    print(f"  [SKIP] robustness CSVs not found ({e})")

print("\n== 3.3b Per-criterion signal counts (Figure 4a) ==")
check("criterion ROR lo>1 & a>=3 (38)", 38, int(((sig.ROR_lo>1)&(sig.a>=3)).sum()))
check("criterion PRR>=2 & a>=3 (36)", 36, int(((sig.PRR>=2)&(sig.a>=3)).sum()))
check("criterion IC025>0 (34)", 34, int((sig.IC025>0).sum()))
check("criterion EB05>1 & a>=3 (38)", 38, int(((sig.EB05_gps>1)&(sig.a>=3)).sum()))

print("\n== 3.5b Secondary-suspect / route totals (sensitivity_stage2; Results 3.5) ==")
try:
    sens = pd.read_csv(os.path.join(DATA, "sensitivity_stage2.csv"))
    frow = sens[sens.drug=="fentanyl"].iloc[0]
    check("fentanyl N_PS all-route (45,476)", 45476, int(frow.N_PS))
    check("fentanyl N_PSSS all-route (100,113)", 100113, int(frow.N_PSSS))
except FileNotFoundError as e:
    print(f"  [SKIP] sensitivity_stage2 not found ({e})")

print("\n== 3.2b FAERS-wide LASA trend (stable ~100) ==")
def per100k_lasa(yr):
    r = tr[(tr.error_cat=="LASA")&(tr.year.astype(str)==str(yr))]
    return None if r.empty else round(float(r.iloc[0].per100k),0)
check("LASA per100k 2013 (~102)", 102, per100k_lasa(2013), tol=1)
check("LASA per100k 2024 (~102)", 102, per100k_lasa(2024), tol=1)

print("\n== 3.6b Confusion pairs (extended; Results 3.6 / Figure 4c) ==")
try:
    cp = pd.read_csv(os.path.join(DATA, "confusion_pairs.csv"))
    dsum = json.load(open(os.path.join(DATA, "deepening_summary.json")))
    def pr(a,b,col="n_reports"):
        r = cp[((cp.drug_a==a)&(cp.drug_b==b))|((cp.drug_a==b)&(cp.drug_b==a))]
        return None if r.empty else float(r.iloc[0][col])
    check("confusion ephedrine↔epinephrine (14)", 14, pr("ephedrine","epinephrine"))
    check("confusion bupivacaine↔lidocaine (16)", 16, pr("bupivacaine","lidocaine"))
    check("confusion rocuronium↔succinylcholine (9)", 9, pr("rocuronium","succinylcholine"))
    check("confusion epinephrine↔phenylephrine (8)", 8, pr("epinephrine","phenylephrine"))
    check("confusion ephedrine↔phenylephrine (8)", 8, pr("ephedrine","phenylephrine"))
    check("confusion midazolam↔vecuronium n (4)", 4, pr("midazolam","vecuronium"))
    check("confusion midazolam↔vecuronium CFR (0.75)", 0.75, pr("midazolam","vecuronium","cfr"), tol=0.01)
    check("confusion bupivacaine↔fentanyl CFR (0.38)", 0.375, pr("bupivacaine","fentanyl","cfr"), tol=0.01)
    check("distinct confusion pairs (70)", 70, dsum["confusion_pairs_distinct"])
    check("confusion pairs recurring, n≥2 (34)", 34, int((cp.n_reports >= 2).sum()))
except FileNotFoundError as e:
    print(f"  [SKIP] confusion_pairs/deepening not found ({e})")

print("\n== 3.6c Drug-held-constant within-drug odds of death (active_comparator; Results 3.6) ==")
try:
    ac = pd.read_csv(os.path.join(DATA, "active_comparator.csv"))
    def wod(d,c):
        r = ac[(ac.drug==d)&(ac.error_cat==c)]
        return None if r.empty else float(r.iloc[0].OR_death_error)
    check("within-drug fentanyl·route odds (12.2)", 12.21, wod("fentanyl","RouteError"), tol=0.05)
    check("within-drug bupivacaine·route odds (8.1)", 8.14, wod("bupivacaine","RouteError"), tol=0.05)
    check("within-drug norepinephrine·dose odds (0.67, null)", 0.67, wod("norepinephrine","DoseError"), tol=0.02)
    # TXA within-drug comparator: LASA axis significant, wrong-route axis NOT independently significant (Results 3.6; Table 1; S7)
    check("within-drug TXA·route odds (1.77, NS)", 1.77, wod("tranexamic acid","RouteError"), tol=0.02)
    check("within-drug TXA·LASA odds (2.61)", 2.61, wod("tranexamic acid","LASA"), tol=0.02)
    sv2 = pd.read_csv(os.path.join(DATA, "severity_gradient.csv"))
    nl2 = sv2[(sv2.drug=="norepinephrine")&(sv2.error_cat=="LASA")].iloc[0]
    check("norepinephrine·LASA fraction serious (0.77)", 0.769, round(float(nl2.frac_serious),3), tol=0.005)
except FileNotFoundError as e:
    print(f"  [SKIP] active_comparator/severity not found ({e})")

print("\n== 3.7b Geography/contamination descriptors + extended indication + reporter (Results 3.7) ==")
try:
    geo = pd.read_csv(os.path.join(DATA, "geography_opioids.csv"))
    grow = geo[(geo.drug=="fentanyl")&(geo.error_cat=="RouteError")].iloc[0]
    check("fentanyl·route median age (33)", 33.0, float(grow.median_age), tol=0.5)
    check("fentanyl·route pct US (86.4)", 86.4, float(grow.pct_US), tol=0.1)
    check("fentanyl·route pct consumer (1.9)", 1.9, float(grow.pct_consumer), tol=0.1)
    ip2 = pd.read_csv(os.path.join(DATA, "indication_profile.csv"))
    def ind2(d,c): return float(ip2[(ip2.drug==d)&(ip2.error_cat==c)].iloc[0].pct_perioperative_indication)
    check("TXA·LASA perioperative-indication % (26.5)", 26.5, ind2("tranexamic acid","LASA"), tol=0.1)
    check("bupivacaine·route perioperative-indication % (46.4)", 46.4, ind2("bupivacaine","RouteError"), tol=0.1)
    rp = pd.read_csv(os.path.join(DATA, "reporter_strata.csv"))
    def hcp(d,c): return float(rp[(rp.drug==d)&(rp.error_cat==c)].iloc[0].pct_HCP)
    check("reporter %HCP TXA·route (92)", 92.4, hcp("tranexamic acid","RouteError"), tol=0.1)
    check("reporter %HCP ropivacaine·LASA (100)", 100.0, hcp("ropivacaine","LASA"), tol=0.1)
    check("reporter %HCP epinephrine·dose (48)", 47.9, hcp("epinephrine","DoseError"), tol=0.1)
    # §3.7 asserts a RANGE over the credible-signal set, not only the two exemplars above:
    # guard the set-level claim so a range can never drift from the table again.
    rp_nf = rp[rp.drug != "fentanyl"]
    rp_ex = rp_nf[~((rp_nf.drug == "epinephrine") & (rp_nf.error_cat == "DoseError"))]
    check("candidate signals excl. epinephrine·dose: %HCP min (74)", 74.3, float(rp_ex.pct_HCP.min()), tol=0.1)
    check("candidate signals excl. epinephrine·dose: %HCP max (100)", 100.0, float(rp_ex.pct_HCP.max()), tol=0.1)
    rp_la = rp_nf[rp_nf.drug.isin(["ropivacaine", "bupivacaine", "lidocaine", "tranexamic acid"])]
    check("neuraxial LA/antifibrinolytic signals: %HCP min (89)", 89.3, float(rp_la.pct_HCP.min()), tol=0.1)
    check("neuraxial LA/antifibrinolytic signals: %HCP max (100)", 100.0, float(rp_la.pct_HCP.max()), tol=0.1)
    check("epinephrine·dose is the lowest %HCP of the candidate signals (48)", 47.9,
          float(rp_nf.pct_HCP.min()), tol=0.1)
    cu = pd.read_csv(os.path.join(DATA, "cumulative_disproportionality.csv"))
    frt = cu[(cu.drug=="fentanyl")&(cu.error_cat=="RouteError")]
    peak = frt[frt.through_year==2019].iloc[0].cum_ROR_death
    check("fentanyl·route cumulative peak 2019 (~266)", 266, round(float(peak),0), tol=1)
except FileNotFoundError as e:
    print(f"  [SKIP] geography/indication/reporter/cumulative not found ({e})")

print("\n== 3.8b E-value CI bounds + vibration medians (Results 3.8; Figure 5d,e) ==")
try:
    evc2 = pd.read_csv(os.path.join(DATA, "evalues.csv"))
    def ecil(d,c): return float(evc2[(evc2.drug==d)&(evc2.error_cat==c)].iloc[0].E_value_CIlow)
    check("E-value CI bound TXA·route (5.4)", 5.4, round(ecil("tranexamic acid","RouteError"),1), tol=0.05)
    check("E-value CI bound vecuronium·LASA (14.9)", 14.9, round(ecil("vecuronium","LASA"),1), tol=0.05)
    cred2 = evc2[evc2.drug!="fentanyl"]
    check("E-value credible CI-bound range min (2.5)", 2.5, round(float(cred2.E_value_CIlow.min()),1), tol=0.05)
    check("E-value credible CI-bound range max (14.9)", 14.9, round(float(cred2.E_value_CIlow.max()),1), tol=0.05)
    rob2 = json.load(open(os.path.join(DATA, "robustness_summary.json")))
    check("vibration TXA·route ROR median (14.2)", 14.2, rob2["vibration"]["tranexamic acid·RouteError"]["median"], tol=0.05)
    check("vibration vecuronium·LASA ROR median (78.2)", 78.2, rob2["vibration"]["vecuronium·LASA"]["median"], tol=0.05)
    check("vibration LASA signal-count median (19)", 19, rob2["vibration"]["LASA_signal_count"]["median"])
except FileNotFoundError as e:
    print(f"  [SKIP] evalues/robustness not found ({e})")

print("\n== 3.9 External corroboration, persistence and interception (08_elevation.py → elevation_summary.json, temporal_nrfit.csv, interception.csv) ==")
try:
    elev = json.load(open(os.path.join(DATA, "elevation_summary.json")))
    L1 = elev["lever1_faers_triangulation"]
    check("neuraxial TXA error reports (route|LASA) (101)", 101, L1["txa_neuraxial_any_n"])
    check("neuraxial TXA error deaths (23)", 23, L1["txa_neuraxial_any_death"])
    check("wrong-route TXA explicitly intrathecal (64)", 64, L1["txa_route_intrathecal_explicit"])
    LN = elev["lever1_nmba_triangulation"]
    check("NMBA·LASA reports (82) [vs Alj 2024 triangulation]", 82, LN["nmba_lasa_n"])
    check("NMBA·LASA deaths (11)", 11, LN["nmba_lasa_death"])
    L4 = elev["lever4"]
    check("dangerous (route+LASA) error reports (1263)", 1263, L4["danger_n"])
    check("dangerous errors intercepted (3)", 3, L4["danger_intercepted"])
    check("dangerous errors intercepted % (0.2)", 0.2, L4["danger_pct_intercepted"], tol=0.05)
    check("dangerous errors with death (314)", 314, L4["danger_death"])
    check("dangerous errors death % (24.9)", 24.9, L4["danger_pct_death"], tol=0.1)
    # wrong-route-specific interception (§3.9 Preventability / Figure 6c): interception.csv RouteError row
    icept = pd.read_csv(os.path.join(DATA, "interception.csv"))
    ir = icept[icept.error_cat == "RouteError"].iloc[0]
    check("wrong-route error reports (802)", 802, int(ir.n_reports))
    check("wrong-route errors intercepted (0)", 0, int(ir.n_intercepted))
    check("wrong-route errors with death (262)", 262, int(ir.n_death))
    check("wrong-route errors death % (32.7)", 32.7, float(ir.pct_death), tol=0.1)
    tnf = pd.read_csv(os.path.join(DATA, "temporal_nrfit.csv"))
    txr = tnf[tnf.signal == "TXA·route"]
    per = {"2013-2015": (2013, 2015), "2016-2020": (2016, 2020), "2021-2025": (2021, 2025)}
    def pcount(a, z): s = txr[(txr.year >= a) & (txr.year <= z)]; return int(s.n_reports.sum()), int(s.n_death.sum())
    check("TXA·route reports 2013-2015 (6)", 6, pcount(2013, 2015)[0])
    check("TXA·route reports 2016-2020 (25)", 25, pcount(2016, 2020)[0])
    check("TXA·route reports 2021-2025 (48)", 48, pcount(2021, 2025)[0])
    check("TXA·route deaths 2021-2025 (10)", 10, pcount(2021, 2025)[1])
except FileNotFoundError as e:
    print(f"  [SKIP] elevation artifacts not found ({e})")

print("\n== 3.9b JADER independent-replication attempt (Limitations; 09_jader_replication.py → jader_summary.json) ==")
try:
    jd = json.load(open(os.path.join(DATA, "jader_summary.json")))
    check("JADER total cases (1,037,161)", 1037161, jd["N_cases"])
    check("JADER db-wide wrong-route error PT rows (51)", 51, jd["db_wide_wrong_route_PT_rows"])
    check("JADER db-wide look-alike error PT rows (2)", 2, jd["db_wide_lasa_PT_rows"])
    check("JADER tranexamic-acid suspect reports (943)", 943, jd["drugs"]["tranexamic acid"]["n_reports"])
    check("JADER TXA wrong-route error PT (0)", 0, jd["drugs"]["tranexamic acid"]["n_wrong_route_PT"])
    check("JADER TXA look-alike error PT (0)", 0, jd["drugs"]["tranexamic acid"]["n_lasa_PT"])
    check("JADER NMBA suspect reports, de-duplicated union (2,848)", 2848, jd["nmba_union_reports"])
    check("JADER NMBA union wrong-route/look-alike error PT (0)", 0, jd["nmba_union_wrong_route_or_lasa_PT"])
except FileNotFoundError as e:
    print(f"  [SKIP] jader_summary.json not found ({e})")

print("\n== 3.10 Empirical-null calibration (10_calibration.py → calibration_summary.json; Figure 7a,b) ==")
try:
    cal = json.load(open(os.path.join(DATA, "calibration_summary.json")))
    check("empirical null centre (0.9)", 0.9, round(cal["rordeath_empirical_null"]["center"], 1), tol=0.05)
    check("empirical null SD (1.5)", 1.5, round(cal["rordeath_empirical_null"]["sd"], 1), tol=0.05)
    check("candidate signals calibrated (11)", 11, cal["n_credible"])
    check("candidate signals surviving calibration (8)", 8, cal["n_survive"])
    check("within-drug null centre (0.2)", 0.2, round(cal["withindrug_empirical_null"]["center"], 1), tol=0.05)
    check("empirical-null z-scores fitted, non-fentanyl (64)", 64, cal["rordeath_empirical_null"]["n_null_fit"])
    check("death-table rows tabulated at >=3 reports (68)", 68, cal["rordeath_empirical_null"]["n_total"])
    # §3.10 / Figure 7a state WHY only 64 of the 100 non-fentanyl cells enter the fit:
    # the >=3-report tabulation threshold (02b_analyze.py), not an unusable confidence interval.
    _nf_cells = set(zip(sig[sig.drug != "fentanyl"].drug, sig[sig.drug != "fentanyl"].error_cat))
    _nf_death = set(zip(dth[dth.drug != "fentanyl"].drug, dth[dth.drug != "fentanyl"].error_cat))
    _absent = _nf_cells - _nf_death
    check("non-fentanyl cells (100)", 100, len(_nf_cells))
    check("non-fentanyl cells below the >=3-report threshold (36)", 36, len(_absent))
    check("of those, cells with no reports at all (18)", 18,
          int(sig[sig.apply(lambda r: (r.drug, r.error_cat) in _absent and r.a == 0, axis=1)].shape[0]))
except FileNotFoundError as e:
    print(f"  [SKIP] calibration_summary.json not found ({e})")

print("\n== 3.11 De-confounding verdict scorecard (11_scorecard.py → scorecard_summary.json; Table 2) ==")
try:
    sc = json.load(open(os.path.join(DATA, "scorecard_summary.json")))
    byd = {(s["drug"], s["error_cat"]): s for s in sc["signals"]}
    check("scorecard signals scored (3)", 3, len(sc["signals"]))
    check("scorecard set-aside (1)", 1, sc["n_set_aside"])
    check("scorecard genuine (2)", 2, sc["n_genuine"])
    fe = byd[("fentanyl", "RouteError")]
    check("scorecard fentanyl·route verdict SET ASIDE", "SET ASIDE (artefact)", fe["verdict"])
    check("scorecard fentanyl·route artefact-flags (3)", 3, fe["artefact_flags"])
    check("scorecard fentanyl·route raw ROR_death (204.8)", 204.8, fe["raw_ROR_death"], tol=0.1)
    tx = byd[("tranexamic acid", "RouteError")]
    check("scorecard TXA·route verdict GENUINE", "GENUINE", tx["verdict"])
    check("scorecard TXA·route supporting axes (5)", 5, tx["n_support"])
    check("scorecard TXA·route provenance supports", "supports", tx["axes"]["provenance"]["verdict"])
    check("scorecard TXA·route indication supports", "supports", tx["axes"]["indication"]["verdict"])
    check("scorecard TXA·route within-drug weak (NS)", "weak", tx["axes"]["within_drug"]["verdict"])
    bu = byd[("bupivacaine", "RouteError")]
    check("scorecard bupivacaine·route verdict GENUINE", "GENUINE", bu["verdict"])
    check("scorecard raw-ROR rank loudest is fentanyl", "fentanyl", sc["raw_ror_rank"][0])
except FileNotFoundError as e:
    print(f"  [SKIP] scorecard_summary.json not found ({e})")

print("\n== 3.12 Bounded-below documented burden floor (12_burden_floor.py → burden_floor.json; Discussion) ==")
try:
    bf = json.load(open(os.path.join(DATA, "burden_floor.json")))
    ff = bf["faers_floor"]; lf = bf["literature_floor"]; cv = bf["convergence"]
    check("burden FAERS intrathecal reports (64)", 64, ff["intrathecal_explicit_reports"])
    check("burden FAERS wrong-route reports (79)", 79, ff["wrong_route_reports"])
    check("burden FAERS wrong-route deaths (13)", 13, ff["wrong_route_deaths"])
    check("burden FAERS intrathecal per year (4.7)", 4.7, ff["intrathecal_per_year"], tol=0.1)
    check("burden literature intrathecal errors (22) [Patel 2023]", 22, lf["intrathecal_errors"])
    check("burden literature deaths (8)", 8, lf["deaths"])
    check("burden literature errors/yr (5.3) [Patel 2023]", 5.3, lf["errors_per_year"], tol=0.1)
    check("burden convergence floor (~5.0/yr, lower bound)", 5.0, cv["documented_events_per_year_floor"], tol=0.1)
except FileNotFoundError as e:
    print(f"  [SKIP] burden_floor.json not found ({e})")

print("\n== 3.13 Bradford Hill evidence synthesis (13_hill.py → hill_summary.json; Supplementary Table S14) ==")
try:
    hl = json.load(open(os.path.join(DATA, "hill_summary.json")))
    vps = {v["viewpoint"]: v for v in hl["viewpoints"]}
    check("Hill viewpoints assembled (9)", 9, len(hl["viewpoints"]))
    check("Hill satisfied (5)", 5, hl["n_satisfied"])
    check("Hill inherent (1)", 1, hl["n_inherent"])
    check("Hill partial (1)", 1, hl["n_partial"])
    check("Hill not-applicable (2)", 2, hl["n_not_applicable"])
    check("Hill Strength status supported", "satisfied", vps["Strength"]["status"])
    check("Hill Specificity N/A", "not_applicable", vps["Specificity"]["status"])
    check("Hill documented floor (~5.0/yr)", 5.0, hl["documented_floor_per_year"], tol=0.1)
except FileNotFoundError as e:
    print(f"  [SKIP] hill_summary.json not found ({e})")

print("\n== 3.14 Canada Vigilance independent external validation (14_canada_vigilance.py → canada_vigilance_summary.json; Results 3.9 / Limitations) ==")
try:
    cv = json.load(open(os.path.join(DATA, "canada_vigilance_summary.json")))
    check("Canada Vigilance total reports (1,252,950)", 1252950, cv["N_reports_total"])
    txa = cv["tranexamic_acid"]
    check("CV tranexamic-acid reports (966)", 966, txa["n_reports"])
    check("CV tranexamic-acid suspect reports (226)", 226, txa["n_suspect"])
    check("CV tranexamic-acid error-coded, drug-present (14)", 14, txa["n_error_PT_present"])
    check("CV tranexamic-acid error-coded, suspect-attributable (4)", 4, txa["n_error_PT_suspect"])
    check("CV tranexamic-acid neuraxial-route, suspect (1)", 1, txa["n_neuraxial_route_suspect"])
    fl = txa["intrathecal_product_confusion_report"]
    check("CV primary report id (967615)", "967615", fl["report_id"])
    check("CV primary role is Suspect", "Suspect", fl["role"])
    check("CV primary route intrathecal", "Intrathecal", fl["routes"][0])
    check("CV primary coded Seizure", True, "Seizure" in fl["toxidrome"])
    check("CV primary coded product-confusion error", True, "Product design confusion" in fl["error_PTs"])
    check("CV primary serious with sequelae", "Serious", fl["seriousness"])
    roc = cv["rocuronium"]
    check("CV rocuronium reports (701)", 701, roc["n_reports"])
    check("CV rocuronium error-coded, drug-present (10)", 10, roc["n_error_PT_present"])
    check("CV rocuronium error-coded, suspect-attributable (6)", 6, roc["n_error_PT_suspect"])
    check("CV rocuronium fatal medication error, suspect (1)", 1, roc["n_fatal_error"])
    check("CV rocuronium wrong-route/accidental error, suspect (1)", 1, roc["n_wrongroute_error"])
    check("CV rocuronium respiratory-arrest error, suspect (3)", 3, roc["n_respiratory_arrest_error"])
    check("CV vecuronium error-coded, suspect-attributable (0)", 0, cv["vecuronium"]["n_error_PT_suspect"])
except FileNotFoundError as e:
    print(f"  [SKIP] canada_vigilance_summary.json not found ({e})")

print("\n== 3.15 Paediatric (<18) subgroup signals (06_deepening.py → pediatric_signals.csv; Results 3.6 / Supplementary Table S16) ==")
try:
    ped = pd.read_csv(os.path.join(DATA, "pediatric_signals.csv"))
    pk = ped[ped.subgroup == "pediatric<18"]
    def pedval(drug, cat, col="ROR"):
        r = pk[(pk.drug == drug) & (pk.error_cat == cat)]
        return None if r.empty else float(r.iloc[0][col])
    check("paediatric signals total (9)", 9, int(pk.signal.sum()))
    check("paediatric non-opioid signals (8)", 8, int(pk[(pk.signal == 1) & (pk.drug != "fentanyl")].shape[0]))
    check("paediatric bupivacaine·route ROR (23.7)", 23.7, pedval("bupivacaine", "RouteError"), tol=0.1)
    check("paediatric bupivacaine·route reports (8)", 8, pedval("bupivacaine", "RouteError", "n_reports"))
    check("paediatric lidocaine·route ROR (12.3)", 12.3, pedval("lidocaine", "RouteError"), tol=0.1)
    check("paediatric rocuronium·LASA ROR (12.5)", 12.5, pedval("rocuronium", "LASA"), tol=0.1)
    check("paediatric norepinephrine·LASA ROR (67.8)", 67.8, pedval("norepinephrine", "LASA"), tol=0.1)
    check("paediatric norepinephrine·route ROR (32.8)", 32.8, pedval("norepinephrine", "RouteError"), tol=0.1)
    check("paediatric epinephrine·route ROR (10.8)", 10.8, pedval("epinephrine", "RouteError"), tol=0.1)
    check("paediatric epinephrine·LASA ROR (4.3)", 4.3, pedval("epinephrine", "LASA"), tol=0.1)
    check("paediatric fentanyl·route ROR (13.4, set aside)", 13.4, pedval("fentanyl", "RouteError"), tol=0.1)
except FileNotFoundError as e:
    print(f"  [SKIP] pediatric_signals.csv not found ({e})")

print("\n== 3.16 Updated TXA case-synthesis (txa_literature_update.json; Results 3.9 / Supplementary Table S17) ==")
try:
    lu = json.load(open(os.path.join(DATA, "txa_literature_update.json")))
    t = lu["tally"]
    check("TXA literature-update additional cases (5)", 5, t["n_additional"])
    check("TXA literature-update cases listed (5)", 5, len(lu["additional_cases"]))
    check("TXA literature-update deaths (1)", 1, t["n_deaths"])
    check("TXA literature-update intrathecal/spinal (4)", 4, t["n_intrathecal_or_spinal"])
    check("TXA literature-update epidural (1)", 1, t["n_epidural"])
    check("TXA literature-update permanent-harm (0)", 0, t["n_permanent_harm"])
    check("TXA update fatal case is Samuel 2024 (PMID 39445087)", "39445087",
          next(c["pmid"] for c in lu["additional_cases"] if c["outcome"] == "death"))
except FileNotFoundError as e:
    print(f"  [SKIP] txa_literature_update.json not found ({e})")

print("\n== 3.17 Leave-one-drug-out pooled within-drug odds of death (15_leave_one_drug.py → leave_one_drug.csv; Results 3.6 / Supplementary Table S18) ==")
try:
    lod = pd.read_csv(os.path.join(DATA, "leave_one_drug.csv"))
    lod_la = lod[lod.error_cat == "LASA"]
    check("S18 LASA base pooled OR (1.58)", 1.58, float(lod_la.iloc[0].MH_OR_base), tol=0.005)
    check("S18 LASA drugs re-fitted (19)", 19, len(lod_la))
    check("S18 LASA leave-one-out min (1.39)", 1.39, float(lod_la.MH_OR.min()), tol=0.005)
    check("S18 LASA leave-one-out max (2.33)", 2.33, float(lod_la.MH_OR.max()), tol=0.005)
    check("S18 LASA fits remaining significant (18 of 19)", 18, int(lod_la.remains_significant.sum()))
    _txa = lod_la[lod_la.drug_omitted == "tranexamic acid"].iloc[0]
    check("S18 LASA omitting tranexamic acid: OR (1.43)", 1.43, float(_txa.MH_OR), tol=0.005)
    check("S18 LASA omitting tranexamic acid: CI lower (1.02)", 1.02, float(_txa.MH_OR_lo), tol=0.005)
    check("S18 LASA omitting tranexamic acid: still significant", 1, int(_txa.remains_significant))
    _lido = lod_la[lod_la.drug_omitted == "lidocaine"].iloc[0]
    check("S18 LASA sole non-significant re-fit is lidocaine (0.99 lower bound)", 0.99, float(_lido.MH_OR_lo), tol=0.005)
    # the other three error types never attain significance under the same stress test
    for _c in ("RouteError", "DoseError", "TimingOther"):
        _g = lod[lod.error_cat == _c]
        check(f"S18 {_c}: significant fits (0 of {len(_g)})", 0, int(_g.remains_significant.sum()))
    # S18 must agree with the pooled estimates already reported in Table S7 / active_comparator_MH.csv
    _mh = pd.read_csv(os.path.join(DATA, "active_comparator_MH.csv"))
    for _c in ("LASA", "RouteError", "DoseError", "TimingOther"):
        _base = float(lod[lod.error_cat == _c].iloc[0].MH_OR_base)
        _ref = float(_mh[_mh.error_cat == _c].iloc[0].MH_OR_death_no_fentanyl)
        check(f"S18 base OR for {_c} matches Table S7 ({_ref})", _ref, _base, tol=0.005)
except FileNotFoundError as e:
    print(f"  [SKIP] leave_one_drug.csv not found ({e})")

# ── Fatal-signal rule: the binding >=3-death criterion (Section 2.6) ──
# The 13 fatal signals require ROR_death_lo>1 AND n_death>=3 AND BH q<0.05; the >=3-death
# floor is BINDING — two BH-significant, ROR_lo>1 cells on two deaths are excluded.
_rule13 = dth[(dth.ROR_death_lo > 1) & (dth.n_death >= 3) & (dth.p_BH < 0.05)]
check("fatal-signal rule (ROR_lo>1 & n_death>=3 & BH) reproduces 13", 13, int(len(_rule13)))
_excluded = dth[(dth.ROR_death_lo > 1) & (dth.p_BH < 0.05) & (dth.n_death < 3)]
check("2-death cells excluded by the >=3-death floor (binding)", 2, int(len(_excluded)))
check("excluded cell sevoflurane·DoseError n_death", 2, cell(dth, "sevoflurane", "DoseError", "n_death"))
check("excluded cell sevoflurane·DoseError ROR_death (17.6)", 17.6, cell(dth, "sevoflurane", "DoseError", "ROR_death"), tol=0.05)
check("excluded cell midazolam·RouteError n_death", 2, cell(dth, "midazolam", "RouteError", "n_death"))
check("excluded cell midazolam·RouteError ROR_death (10.1)", 10.1, cell(dth, "midazolam", "RouteError", "ROR_death"), tol=0.05)

# ── Table S8 severity gradient: 43 disproportionately-serious combinations (full set) ──
try:
    _sg = pd.read_csv(os.path.join(DATA, "severity_gradient.csv"))
    check("Table S8: combinations tabulated in severity_gradient.csv (68)", 68, len(_sg))
    _lr = _sg[(_sg.drug == "lidocaine") & (_sg.error_cat == "RouteError")]
    check("Table S8 exemplar lidocaine·wrong-route in full set (n_reports 103)", 103, int(_lr.iloc[0].n_reports))
except FileNotFoundError as e:
    print(f"  [SKIP] severity_gradient.csv not found ({e})")

# ── Error-type heterogeneity test (Section 3.6 / 16_heterogeneity.py) ──
# Formal test that the error TYPE modifies within-drug lethality, so finding (a) does not
# rest on a difference-in-significance comparison.
try:
    _het = json.load(open(os.path.join(DATA, "heterogeneity_test.json")))
    _A = _het["test_A_cochran_Q"]; _B = _het["test_B_lrt_drug_stratified_logit"]
    check("heterogeneity Cochran Q (8.1)", 8.1, _A["Q"], tol=0.05)
    check("heterogeneity Q df", 3, _A["df"])
    check("heterogeneity Q p (0.044)", 0.044, _A["p"], tol=0.001)
    check("heterogeneity I^2 % (63)", 63, _A["I2_percent"], tol=0.5)
    check("heterogeneity Q rejects homogeneity at 0.05", "True", str(_A["reject_homogeneity_at_0.05"]))
    check("heterogeneity LRT chi2 (8.6)", 8.6, _B["LR_chi2"], tol=0.06)
    check("heterogeneity LRT p (0.035)", 0.035, _B["p"], tol=0.001)
    # the test must reproduce the frozen MH pooled ORs (no-fentanyl) exactly
    _mh2 = pd.read_csv(os.path.join(DATA, "active_comparator_MH.csv"))
    for _c in ("RouteError", "LASA", "DoseError", "TimingOther"):
        _ref = float(_mh2[_mh2.error_cat == _c].iloc[0].MH_OR_death_no_fentanyl)
        _got = _het["pooled_estimates_no_fentanyl"][_c]["MH_OR"]
        check(f"heterogeneity pooled OR for {_c} matches Table S7 ({_ref})", _ref, _got, tol=0.0005)
except FileNotFoundError as e:
    print(f"  [SKIP] heterogeneity_test.json not found ({e})")

print("\n== 3.6b Cochran Q calibrated against the shared-referent dependence (16_heterogeneity.py) ==")
try:
    _hetC = json.load(open(os.path.join(DATA, "heterogeneity_test.json")))["test_C_shared_referent_calibration"]
    check("Q calibration bootstrap replicates (10000)", 10000, _hetC["replicates"])
    check("Q calibration seed (20260720)", 20260720, _hetC["seed"])
    check("Q calibration null mean Q (2.88)", 2.88, _hetC["null_mean_Q"], tol=0.005)
    check("Q calibration null Q 95th pct (7.40)", 7.40, _hetC["null_Q_95th_percentile"], tol=0.005)
    check("Q calibration empirical type-I at 0.05 (0.041)", 0.041, _hetC["empirical_type_I_at_nominal_0.05"], tol=0.0005)
    check("Q calibration: nominal test is conservative", "conservative", _hetC["direction"])
    check("Q calibrated p (0.035)", 0.035, _hetC["calibrated_p"], tol=0.0006)
    check("Q calibrated p < nominal chi2 p", True, _hetC["calibrated_p"] < _hetC["nominal_chi2_p"])
    check("chi2 95th pct exceeds empirical null 95th pct (conservatism)", True,
          _hetC["chi2_95th_percentile"] > _hetC["null_Q_95th_percentile"])
    _ns = _hetC["nuisance_sensitivity"]
    check("Q calibration nuisance grid settings (7)", 7, len(_ns["grid"]))
    check("Q calibration nuisance type-I min (0.039)", 0.039, _ns["empirical_type_I_range"][0], tol=0.0005)
    check("Q calibration nuisance type-I max (0.047)", 0.047, _ns["empirical_type_I_range"][1], tol=0.0005)
    check("Q calibration nuisance calibrated-p min (0.034)", 0.034, round(_ns["calibrated_p_range"][0], 3), tol=0.0006)
    check("Q calibration nuisance calibrated-p max (0.041)", 0.041, round(_ns["calibrated_p_range"][1], 3), tol=0.0006)
    check("Q calibration conservative under every nuisance setting", True, _ns["type_I_never_exceeds_nominal"])
    check("calibrated p never exceeds nominal under any nuisance setting (derived from the grid)", True,
          bool(max(x["calibrated_p"] for x in _ns["grid"]) <= _hetC["nominal_chi2_p"]))
    # the decisive nuisance: between-drug dispersion turns the nominal test ANTI-conservative
    _bd = _hetC["between_drug_dispersion"]
    _tw = _bd["tau_within_error_type"]
    check("between-drug tau, wrong route (0.90)", 0.90, _tw["RouteError"]["tau"], tol=0.005)
    check("between-drug tau, LASA (0.64)", 0.64, _tw["LASA"]["tau"], tol=0.005)
    check("between-drug tau, timing/other (0.54)", 0.54, _tw["TimingOther"]["tau"], tol=0.005)
    check("between-drug tau, dosing (0.24)", 0.24, _tw["DoseError"]["tau"], tol=0.005)
    check("between-drug tau range low (0.24)", 0.24, _bd["tau_range_observed"][0], tol=0.005)
    check("between-drug tau range high (0.90)", 0.90, _bd["tau_range_observed"][1], tol=0.005)
    _bt = {g["tau"]: g for g in _bd["bootstrap_by_tau"]}
    check("type-I at tau=0 (4.3%, conservative)", 0.043, _bt[0.0]["empirical_type_I"], tol=0.0006)
    check("type-I at tau=0.25 (6.0%, anti-conservative)", 0.060, _bt[0.25]["empirical_type_I"], tol=0.0006)
    check("type-I at tau=0.50 (11.6%, anti-conservative)", 0.116, _bt[0.5]["empirical_type_I"], tol=0.0006)
    check("tau=0 direction is conservative", "conservative", _bt[0.0]["direction"])
    check("tau=0.25 direction is anti-conservative", "anti-conservative", _bt[0.25]["direction"])
    check("tau=0.50 direction is anti-conservative", "anti-conservative", _bt[0.5]["direction"])
    _rd = _hetC["referent_dependence_decomposition"]
    check("referent decomposition: independent referent arms type-I (4.3%)", 0.0425,
          _hetC["referent_dependence_decomposition"]["type_I_independent_referents"], tol=0.0002)
    check("referent decomposition: shared referent arms type-I (3.8%)", 0.0382,
          _hetC["referent_dependence_decomposition"]["type_I_shared_referent"], tol=0.0002)
    check("referent decomposition is the difference of the two arms", True,
          bool(abs(_hetC["referent_dependence_decomposition"]["attributable_to_shared_referent"] -
                   (_hetC["referent_dependence_decomposition"]["type_I_independent_referents"] -
                    _hetC["referent_dependence_decomposition"]["type_I_shared_referent"])) < 1e-9))
    check("conservatism attributable to the shared referent (0.004)", 0.004,
          round(_rd["attributable_to_shared_referent"], 3), tol=0.0006)
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] test_C_shared_referent_calibration not found ({e})")

print("\n== 3.10b Empirical-null calibration, selection-free BH family (10_calibration.py) ==")
try:
    _calA = json.load(open(os.path.join(DATA, "calibration_summary.json")))["calibrated_bh_over_all_cells"]
    check("selection-free BH family size (64)", 64, _calA["family_size"])
    check("selection-free BH survivors (4 of 11)", 4, _calA["n_survive"])
    check("selection-free BH candidate set still 11", 11, _calA["n_credible"])
    check("selection-free BH: cells reaching q<0.05 at all (4)", 4, _calA["n_q05_all_cells"])
    check("selection-free BH discovers no cell outside the credible set", True, _calA["no_new_discovery"])
    for _s in ("tranexamic acid·RouteError", "tranexamic acid·LASA", "ropivacaine·LASA", "lidocaine·LASA"):
        check(f"selection-free BH survivor includes {_s}", True, _s in _calA["survivors"])
    # the two primary signals carry the two smallest calibrated q-values of all 64 combinations
    _cs = json.load(open(os.path.join(DATA, "calibration_summary.json")))["rordeath_empirical_null"]
    _c0, _s0 = _cs["center"], _cs["sd_used"]
    from scipy import stats as _st
    from statsmodels.stats.multitest import multipletests as _mt
    _b = dth.copy()
    _b["_se"] = (np.log(_b.ROR_death_hi) - np.log(_b.ROR_death_lo)) / (2 * 1.96)
    _b = _b[np.isfinite(_b._se) & (_b._se > 0) & (_b.drug != "fentanyl")].copy()
    _b["_z"] = np.log(_b.ROR_death.clip(lower=1e-3)) / _b._se
    _b["_q"] = _mt(_b._z.apply(lambda x: 2 * _st.norm.sf(abs((x - _c0) / _s0))), method="fdr_bh")[1]
    _b = _b.sort_values("_q").reset_index(drop=True)
    check("smallest calibrated q of all 64 is TXA·LASA", True,
          (_b.iloc[0].drug == "tranexamic acid") and (_b.iloc[0].error_cat == "LASA"))
    check("2nd-smallest calibrated q of all 64 is TXA·wrong-route", True,
          (_b.iloc[1].drug == "tranexamic acid") and (_b.iloc[1].error_cat == "RouteError"))
    check("TXA·LASA calibrated q over all 64 (0.0035)", 0.0035, round(float(_b.iloc[0]._q), 4), tol=0.00006)
    check("TXA·wrong-route calibrated q over all 64 (0.0056)", 0.0056, round(float(_b.iloc[1]._q), 4), tol=0.00006)
    # Table 2 axis 5 is scored on the primary 11-signal family; bupivacaine·wrong-route survives there
    # but NOT under the stricter selection-free family — the caveat now stated in the Table 2 caption.
    check("bupivacaine·wrong-route survives the primary (11-signal) calibration family", True,
          any(r["drug"] == "bupivacaine" and r["error_cat"] == "RouteError" and r["survives"] == 1
              for r in json.load(open(os.path.join(DATA, "calibration_summary.json")))["credible_calibrated"]))
    check("bupivacaine·wrong-route does NOT survive the selection-free family", False,
          "bupivacaine·RouteError" in _calA["survivors"])
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] calibrated_bh_over_all_cells not found ({e})")

print("\n== 2.6/3.7 newly disclosed methodological quantities ==")
# EBGM prior mean (Methods 2.6): reconstructed exactly as 02b_analyze.py fits it
_rr = (sig["a"].astype(float).clip(lower=0.5)) / sig["E_exp"].clip(1e-6)
check("EBGM gamma prior mean alpha/beta (7.6)", 7.6, round(float(_rr.mean()), 1), tol=0.05)
# Provenance axis 1 applied to all 11 candidate signals (Section 3.7 / Table S9 note)
try:
    _pv = pd.read_csv(os.path.join(DATA, "provenance_strata.csv"))
    _w = _pv[_pv.stratum.isin(["US", "exUS"])]
    _rat = {}
    for (_d, _c), _g in _w.groupby(["drug", "error_cat"]):
        if _d == "fentanyl":
            continue
        _u = _g[_g.stratum == "US"].iloc[0]; _x = _g[_g.stratum == "exUS"].iloc[0]
        _rat[(_d, _c)] = _u.ROR_death / _x.ROR_death
    check("candidate signals flagged by the >10x provenance axis (1)", 1, sum(1 for v in _rat.values() if v > 10))
    check("that signal is lidocaine.LASA", True, max(_rat, key=_rat.get) == ("lidocaine", "LASA"))
    check("lidocaine.LASA US ROR_death (16.4)", 16.4, round(float(_w[(_w.drug == "lidocaine") & (_w.error_cat == "LASA") & (_w.stratum == "US")].iloc[0].ROR_death), 1), tol=0.05)
    check("lidocaine.LASA ex-US ROR_death (0.8)", 0.8, round(float(_w[(_w.drug == "lidocaine") & (_w.error_cat == "LASA") & (_w.stratum == "exUS")].iloc[0].ROR_death), 1), tol=0.05)
    check("lidocaine.LASA US/ex-US ratio (~21)", 21, round(_rat[("lidocaine", "LASA")]), tol=0.5)
    _nxt = sorted((v for k, v in _rat.items() if k != ("lidocaine", "LASA")), reverse=True)[0]
    check("next-largest credible-signal provenance ratio (7.6)", 7.6, round(_nxt, 1), tol=0.05)
    _lu = _w[(_w.drug == "lidocaine") & (_w.error_cat == "LASA") & (_w.stratum == "US")].iloc[0]
    _lx = _w[(_w.drug == "lidocaine") & (_w.error_cat == "LASA") & (_w.stratum == "exUS")].iloc[0]
    _seu = (math.log(_lu.hi) - math.log(_lu.lo)) / (2 * 1.96); _sex = (math.log(_lx.hi) - math.log(_lx.lo)) / (2 * 1.96)
    _z = (math.log(_lu.ROR_death) - math.log(_lx.ROR_death)) / math.sqrt(_seu ** 2 + _sex ** 2)
    check("lidocaine.LASA US-vs-exUS heterogeneity z (2.77)", 2.77, round(_z, 2), tol=0.02)
except FileNotFoundError as e:
    print(f"  [SKIP] provenance_strata.csv not found ({e})")
# Figure 4 legend disclosures
try:
    _mcp = pd.read_csv(os.path.join(DATA, "signals_multicondition.csv")).pivot_table(
        index=["drug", "error_cat"], columns="condition", values="EBGM_gps")
    check("Fig4b cells below the 0.3 floor, main (20)", 20, int((_mcp["main_narrowPS"] < 0.3).sum()))
    check("Fig4b cells below the 0.3 floor, broad route (24)", 24, int((_mcp["sensRoute_broadPS"] < 0.3).sum()))
    check("Fig4b cells below the 0.3 floor, PS+SS (29)", 29, int((_mcp["sensRole_narrowPSSS"] < 0.3).sum()))
except FileNotFoundError as e:
    print(f"  [SKIP] signals_multicondition.csv not found ({e})")
try:
    _sv = pd.read_csv(os.path.join(DATA, "severity_gradient.csv"))
    check("Fig4d points plotted (>=10 reports) (43)", 43, int((_sv.n_reports >= 10).sum()))
except FileNotFoundError as e:
    print(f"  [SKIP] severity_gradient.csv not found ({e})")
try:
    _cf = pd.read_csv(os.path.join(DATA, "confusion_pairs.csv"))
    check("Fig4c pairs drawn (n>=4) (15)", 15, int((_cf.n_reports >= 4).sum()))
except FileNotFoundError as e:
    print(f"  [SKIP] confusion_pairs.csv not found ({e})")
# Figure 6b deaths overlay, by NRFit window
try:
    _el = json.load(open(os.path.join(DATA, "elevation_summary.json")))["lever3_txa_route_by_period"]
    for _lab, _exp in zip(("pre-standard", "rollout", "later"), (3, 0, 10)):
        check(f"Fig6b deaths overlay, {_lab} window ({_exp})", _exp, _el[("pre-standard", "rollout", "later").index(_lab)]["deaths"])
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] elevation_summary.json lever3 not found ({e})")

print("\n== 3.4b Deaths/reports underlying the candidate fatal signals (Results 3.4, 4.1) ==")
for _d, _c, _nd, _nr in [("ropivacaine", "LASA", 6, 14), ("vecuronium", "LASA", 4, 11),
                         ("tranexamic acid", "LASA", 11, 49), ("lidocaine", "LASA", 10, 56),
                         ("rocuronium", "LASA", 6, 35), ("norepinephrine", "DoseError", 7, 51),
                         ("bupivacaine", "RouteError", 9, 69), ("bupivacaine", "LASA", 4, 33),
                         ("epinephrine", "LASA", 7, 87), ("epinephrine", "DoseError", 17, 282),
                         ("fentanyl", "DoseError", 9, 43)]:
    _r = dth[(dth.drug == _d) & (dth.error_cat == _c)].iloc[0]
    check(f"{_d}.{_c} n_death ({_nd})", _nd, int(_r.n_death))
    check(f"{_d}.{_c} n_reports ({_nr})", _nr, int(_r.n_reports))
# "second- and third-largest death counts of the credible set" (Manuscript 4.1)
_cr = dth[(dth.signal_death == 1) & (dth.drug != "fentanyl")].sort_values("n_death", ascending=False)
check("credible set: 2nd-largest death count is TXA.wrong-route", True,
      bool(_cr.iloc[1].drug == "tranexamic acid" and _cr.iloc[1].error_cat == "RouteError"))
check("credible set: 3rd-largest death count is TXA.LASA", True,
      bool(_cr.iloc[2].drug == "tranexamic acid" and _cr.iloc[2].error_cat == "LASA"))
check("candidate signals resting on single-digit deaths (7)", 7, int((_cr.n_death < 10).sum()))

print("\n== 3.1b Figure 1 cascade counts (Figure 1 legend) ==")
check("raw DEMO report records (20,113,765)", 20113765, flow["raw_demo_rows"])
check("deleted cases removed (225,016)", 225016, flow["deleted_cases"])
check("collapsed resubmitted case-version rows (2,665,135)", 2665135,
      flow["raw_demo_rows"] - flow["deduped_cases_N"] - flow["deleted_cases"])

print("\n== 3.8b Vibration grid and E-value CI bounds (Results 3.8, Figure 5d,e) ==")
try:
    _vib = pd.read_csv(os.path.join(DATA, "vibration_effects.csv"))
    check("vibration: pre-specified analytic specifications (32)", 32, len(_vib))
    check("vibration grid = route x role x abuse x continuity x min_reports (32 distinct)", 32,
          int(_vib[["route", "role", "abuse_filter", "continuity", "min_reports"]].drop_duplicates().shape[0]))
    _rb = json.load(open(os.path.join(DATA, "robustness_summary.json")))["vibration"]
    check("vibration TXA.route ROR range lo (8.0)", 8.0, round(_rb["tranexamic acid\u00b7RouteError"]["lo"], 1), tol=0.05)
    check("vibration TXA.route ROR range hi (26.8)", 26.8, round(_rb["tranexamic acid\u00b7RouteError"]["hi"], 1), tol=0.05)
    check("vibration vecuronium.LASA ROR range lo (36.3)", 36.3, round(_rb["vecuronium\u00b7LASA"]["lo"], 1), tol=0.05)
    check("vibration vecuronium.LASA ROR range hi (130.1)", 130.1, round(_rb["vecuronium\u00b7LASA"]["hi"], 1), tol=0.05)
    check("vibration LASA signal-count range lo (18)", 18, _rb["LASA_signal_count"]["lo"])
    check("vibration LASA signal-count range hi (19)", 19, _rb["LASA_signal_count"]["hi"])
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] vibration/E-value artifacts not found ({e})")

print("\n== 3.7b Provenance CIs and the Table 2 scorecard axis values ==")
try:
    _pv = pd.read_csv(os.path.join(DATA, "provenance_strata.csv"))
    def _pr(d, c, s, col):
        r = _pv[(_pv.drug == d) & (_pv.error_cat == c) & (_pv.stratum == s)]
        return None if r.empty else float(r.iloc[0][col])
    check("fentanyl.route US ROR_death CI lo (428)", 428.04, _pr("fentanyl", "RouteError", "US", "lo"), tol=0.5)
    check("fentanyl.route US ROR_death CI hi (1122)", 1121.69, _pr("fentanyl", "RouteError", "US", "hi"), tol=0.5)
    check("fentanyl.route ex-US ROR_death CI lo (4.1)", 4.14, _pr("fentanyl", "RouteError", "exUS", "lo"), tol=0.05)
    check("fentanyl.route ex-US ROR_death CI hi (15.6)", 15.58, _pr("fentanyl", "RouteError", "exUS", "hi"), tol=0.05)
    check("Table 2 axis 1: bupivacaine.route US ROR_death (6.0)", 5.99, _pr("bupivacaine", "RouteError", "US", "ROR_death"), tol=0.05)
    check("Table 2 axis 1: bupivacaine.route ex-US ROR_death (2.7)", 2.67, _pr("bupivacaine", "RouteError", "exUS", "ROR_death"), tol=0.05)
    _ltn = pd.read_csv(os.path.join(DATA, "lt_without_death.csv"))
    check("Table 2 axis 4: bupivacaine.route LT-non-fatal ROR (20.4)", 20.35,
          float(_ltn[(_ltn.drug == "bupivacaine") & (_ltn.error_cat == "RouteError")].iloc[0].ROR_LT_nodeath), tol=0.05)
    _ip = pd.read_csv(os.path.join(DATA, "indication_profile.csv"))
    check("fentanyl.route reports with ANY indication (9.5%)", 9.5,
          float(_ip[(_ip.drug == "fentanyl") & (_ip.error_cat == "RouteError")].iloc[0].pct_with_indication), tol=0.05)
except (FileNotFoundError, KeyError, IndexError) as e:
    print(f"  [SKIP] provenance/LT/indication artifacts not found ({e})")

print("\n== S5/S15 artifacts not previously gated ==")
try:
    _un = pd.read_csv(os.path.join(DATA, "unmatched_error_pts.csv"))
    check("Table S5: unmatched candidate error PTs (211)", 211, len(_un))
except FileNotFoundError as e:
    print(f"  [SKIP] unmatched_error_pts.csv not found ({e})")
try:
    _tx = pd.read_csv(os.path.join(DATA, "toxidrome_enrichment.csv"))
    check("toxidrome analysis was run and is tabulated (rows > 0)", True, bool(len(_tx) > 0))
except FileNotFoundError as e:
    print(f"  [SKIP] toxidrome_enrichment.csv not found ({e})")
try:
    _cv2 = json.load(open(os.path.join(DATA, "canada_vigilance_summary.json")))
    check("CV rocuronium suspect reports (297)", 297, _cv2["rocuronium"]["n_suspect"])
    check("CV vecuronium reports (92)", 92, _cv2["vecuronium"]["n_reports"])
    check("CV vecuronium suspect reports (26)", 26, _cv2["vecuronium"]["n_suspect"])
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] canada_vigilance_summary.json fields not found ({e})")

print("\n== 3.5b Pre-specified sensitivity (iv): mutually-exclusive vs multi-label typing (Table S19) ==")
try:
    _ml = json.load(open(os.path.join(DATA, "multilabel_sensitivity.json")))
    check("S19 multi-label: ME report space (918,917)", 918917, _ml["ME_report_space"])
    check("S19 reports mapping to >1 error category (26,796)", 26796, _ml["reports_with_more_than_one_error_category"])
    check("S19 pct of ME reports multi-category (2.92)", 2.92, _ml["pct_reports_multi_category"], tol=0.005)
    check("S19 mutually-exclusive signals reproduce the main analysis (34)", 34, _ml["mutually_exclusive"]["signals_total"])
    check("S19 multi-label signals (35)", 35, _ml["multi_label"]["signals_total"])
    check("S19 signals present under BOTH typings (34)", 34, _ml["concordance"]["signals_in_both"])
    check("S19 signals lost under multi-label typing (0)", 0, len(_ml["concordance"]["only_mutually_exclusive"]))
    check("S19 extra multi-label-only signal is vecuronium.TimingOther", "['vecuronium\u00b7TimingOther']",
          str(_ml["concordance"]["only_multi_label"]))
    check("S19 LASA signal count, mutually exclusive (19)", 19, _ml["LASA_signals_exclusive"])
    check("S19 LASA signal count, multi-label (19)", 19, _ml["LASA_signals_multilabel"])
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] multilabel_sensitivity.json not found ({e})")

print("\n== 3.6c Co-report counts newly cited in Results 3.6 / Figure 4c legend ==")
try:
    _cf2 = pd.read_csv(os.path.join(DATA, "confusion_pairs.csv"))
    def _pair(a, z, col="n_reports"):
        r = _cf2[((_cf2.drug_a == a) & (_cf2.drug_b == z)) | ((_cf2.drug_a == z) & (_cf2.drug_b == a))]
        return None if r.empty else int(r.iloc[0][col])
    for _a, _z, _n in [("atracurium", "midazolam", 9), ("neostigmine", "phenylephrine", 10),
                       ("bupivacaine", "epinephrine", 11), ("bupivacaine", "fentanyl", 8),
                       ("rocuronium", "sugammadex", 6), ("propofol", "tranexamic acid", 5),
                       ("phenylephrine", "succinylcholine", 4)]:
        check(f"co-reports {_a}<->{_z} ({_n})", _n, _pair(_a, _z))
    # "three further recurrent pairs outside those clusters" — the set, not just the counts
    _named = {("ephedrine", "epinephrine"), ("epinephrine", "phenylephrine"), ("ephedrine", "phenylephrine"),
              ("rocuronium", "succinylcholine"), ("atracurium", "midazolam"), ("midazolam", "vecuronium"),
              ("bupivacaine", "lidocaine"), ("bupivacaine", "tranexamic acid"), ("epinephrine", "lidocaine"),
              ("bupivacaine", "epinephrine"), ("bupivacaine", "fentanyl"), ("rocuronium", "sugammadex")}
    _out = sorted(f"{r.drug_a}<->{r.drug_b}" for r in _cf2[_cf2.n_reports >= 4].itertuples()
                  if (r.drug_a, r.drug_b) not in _named and (r.drug_b, r.drug_a) not in _named)
    check("recurrent pairs outside the named clusters and caveat (3)", 3, len(_out))
except FileNotFoundError as e:
    print(f"  [SKIP] confusion_pairs.csv not found ({e})")

print("\n== 3.9b Notoriety-bias caveat and the cumulative trajectories (Results 3.7iii / 3.9) ==")
try:
    _tn = pd.read_csv(os.path.join(DATA, "temporal_nrfit.csv"))
    _tr = _tn[_tn.signal == "TXA\u00b7route"]
    _late = _tr[_tr.year >= 2024]
    check("TXA.wrong-route reports arriving in 2024-2025 (41)", 41, int(_late.n_reports.sum()))
    check("TXA.wrong-route deaths arriving in 2024-2025 (8)", 8, int(_late.n_death.sum()))
    check("that is 52% of the 79 wrong-route reports", 52, round(100 * int(_late.n_reports.sum()) / int(_tr.n_reports.sum())))
    _cu = pd.read_csv(os.path.join(DATA, "cumulative_disproportionality.csv"))
    def _cum(d, c, y):
        r = _cu[(_cu.drug == d) & (_cu.error_cat == c) & (_cu.through_year == y)]
        return None if r.empty else float(r.iloc[0].cum_ROR_death)
    check("cumulative TXA.route through 2015 (46.0)", 45.98, _cum("tranexamic acid", "RouteError", 2015), tol=0.05)
    check("cumulative TXA.route trough through 2020 (3.9)", 3.88, _cum("tranexamic acid", "RouteError", 2020), tol=0.05)
    check("cumulative TXA.route through 2025 (6.9)", 6.95, _cum("tranexamic acid", "RouteError", 2025), tol=0.05)
    check("cumulative TXA.LASA through 2015 (91.9)", 91.92, _cum("tranexamic acid", "LASA", 2015), tol=0.05)
    check("cumulative TXA.LASA through 2025 (10.2)", 10.21, _cum("tranexamic acid", "LASA", 2025), tol=0.05)
    check("cumulative vecuronium.LASA through 2016 (12.6)", 12.57, _cum("vecuronium", "LASA", 2016), tol=0.05)
    check("cumulative vecuronium.LASA through 2025 (20.2)", 20.16, _cum("vecuronium", "LASA", 2025), tol=0.05)
    _v16 = _cu[(_cu.drug == "vecuronium") & (_cu.error_cat == "LASA") & (_cu.through_year == 2016)].iloc[0]
    _v25 = _cu[(_cu.drug == "vecuronium") & (_cu.error_cat == "LASA") & (_cu.through_year == 2025)].iloc[0]
    check("vecuronium.LASA CI through 2016 lo (1.4)", 1.4, float(_v16.lo), tol=0.05)
    check("vecuronium.LASA CI through 2016 hi (112.5)", 112.51, float(_v16.hi), tol=0.05)
    check("vecuronium.LASA CI through 2025 lo (5.9)", 5.9, float(_v25.lo), tol=0.05)
    check("vecuronium.LASA CI through 2025 hi (68.9)", 68.86, float(_v25.hi), tol=0.05)
    check("the two vecuronium CIs overlap wholly", True, bool(float(_v25.lo) < float(_v16.hi) and float(_v16.lo) < float(_v25.hi)))
except (FileNotFoundError, KeyError, IndexError) as e:
    print(f"  [SKIP] temporal/cumulative artifacts not found ({e})")

print("\n== 3.6d Leave-one-drug: the named non-significant fit and the printed bounds ==")
try:
    _lod = pd.read_csv(os.path.join(DATA, "leave_one_drug.csv"))
    _la = _lod[_lod.error_cat == "LASA"]
    check("the sole non-significant LASA leave-one-drug fit is lidocaine", "['lidocaine']",
          str(sorted(_la[_la.remains_significant == 0].drug_omitted.tolist())))
    _txa = _la[_la.drug_omitted == "tranexamic acid"].iloc[0]
    _lid = _la[_la.drug_omitted == "lidocaine"].iloc[0]
    check("omit-TXA pooled OR hi (2.00)", 2.00, float(_txa.MH_OR_hi), tol=0.005)
    check("omit-lidocaine pooled OR hi (1.94)", 1.94, float(_lid.MH_OR_hi), tol=0.005)
    check("remains_significant flag equals (CI lower > 1) row-wise", True,
          bool(((_la.MH_OR_lo > 1).astype(int) == _la.remains_significant).all()))
except (FileNotFoundError, KeyError, IndexError) as e:
    print(f"  [SKIP] leave_one_drug.csv fields not found ({e})")

print("\n== 3.6e Heterogeneity: replicate counts and summaries derived, not echoed ==")
try:
    _hC = json.load(open(os.path.join(DATA, "heterogeneity_test.json")))["test_C_shared_referent_calibration"]
    check("nuisance grid replicates (4,000) [manuscript: 'matched 4,000-replicate grid']", 4000,
          _hC["nuisance_sensitivity"]["replicates"])
    check("between-drug dispersion grid replicates (4,000)", 4000, _hC["between_drug_dispersion"]["replicates"])
    _g = _hC["nuisance_sensitivity"]["grid"]
    check("nuisance type-I range is the min/max of its own grid", True,
          bool(_hC["nuisance_sensitivity"]["empirical_type_I_range"] ==
               [min(x["empirical_type_I"] for x in _g), max(x["empirical_type_I"] for x in _g)]))
    check("nuisance 'never exceeds nominal' is derived from the grid", True,
          bool(_hC["nuisance_sensitivity"]["type_I_never_exceeds_nominal"] ==
               (max(x["empirical_type_I"] for x in _g) <= 0.05)))
    for _r in _hC["between_drug_dispersion"]["bootstrap_by_tau"]:
        check(f"tau={_r['tau']} direction is derived from its own type-I", True,
              bool(_r["direction"] == ("conservative" if _r["empirical_type_I"] <= 0.05 else "anti-conservative")))
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] heterogeneity_test.json fields not found ({e})")

print("\n== 3.5c Table S19: panel-restricted overlap, the route identity, and the signal SET ==")
try:
    _ml2 = json.load(open(os.path.join(DATA, "multilabel_sensitivity.json")))
    _po = _ml2["panel_cohort_overlap"]
    check("S19 panel-cohort ME reports (2,605)", 2605, _po["panel_ME_reports"])
    check("S19 panel-cohort multi-category reports (226)", 226, _po["panel_multi_category_reports"])
    check("S19 panel-cohort multi-category pct (8.7)", 8.7, _po["pct_panel_multi_category"], tol=0.05)
    check("S19 TXA.LASA reports, exclusive typing (49)", 49, _po["txa_LASA_reports_exclusive"])
    check("S19 TXA.LASA reports, multi-label typing (82)", 82, _po["txa_LASA_reports_multilabel"])
    check("S19 wrong-route row is an identity by construction (derived from the event-set sizes)", True,
          bool(_ml2["event_set_growth_by_type"]["RouteError"]["exclusive_events"] ==
               _ml2["event_set_growth_by_type"]["RouteError"]["multilabel_events"]))
    _gr = _ml2["event_set_growth_by_type"]
    check("S19 LASA event-set growth (+3.1%)", 3.1, _gr["LASA"]["pct_growth"], tol=0.05)
    check("S19 dosing event-set growth (+0.9%)", 0.9, _gr["DoseError"]["pct_growth"], tol=0.05)
    check("S19 timing/other event-set growth (+13.6%)", 13.6, _gr["TimingOther"]["pct_growth"], tol=0.05)
    # the claim "reproduces its 34 signals exactly" is a SET identity, not a count
    _frozen = sorted(f"{r.drug}\u00b7{r.error_cat}" for r in sig[sig.signal == 1].itertuples())
    check("S19 exclusive arm reproduces the frozen signal SET exactly", True,
          bool(_ml2["signal_cells_exclusive"] == _frozen))
    check("S19 multi-label arm is a strict superset of the frozen signal set", True,
          bool(set(_frozen) < set(_ml2["signal_cells_multilabel"])))
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] multilabel_sensitivity.json fields not found ({e})")

print("\n== 2.5b Error-taxonomy sensitivity: 42 vs 49 preferred terms (18_pt_expansion_sensitivity.py) ==")
try:
    _pt = json.load(open(os.path.join(DATA, "pt_expansion_sensitivity.json")))
    _a, _z, _v = _pt["map42_primary"], _pt["map49_expanded"], _pt["verdict"]
    check("PT sensitivity: seven candidate PTs added (42 -> 49)", 49, _z["n_PT"])
    check("PT sensitivity: primary arm uses the frozen 42-PT map", 42, _a["n_PT"])
    # fidelity: the 42-PT arm, recomputed on a FRESH download of the raw FAERS files, must
    # reproduce the frozen primary analysis exactly
    check("PT fidelity: 42-PT arm reproduces the frozen ME report space (918,917)", 918917, _a["ME_report_space"])
    check("PT fidelity: 42-PT arm reproduces the 34 reporting signals", 34, _a["E1_signals"])
    check("PT fidelity: 42-PT arm reproduces the 9/19/1/5 split", "{'RouteError': 9, 'LASA': 19, 'DoseError': 1, 'TimingOther': 5}", str(_a["E1_by_type"]))
    check("PT fidelity: 42-PT arm reproduces the 13 death-vs-non-death signals", 13, _a["E2_fatal_signals"])
    check("PT fidelity: 42-PT arm reproduces the 11 non-fentanyl fatal signals", 11, _a["E2_nonfentanyl_fatal"])
    check("PT fidelity: 42-PT arm reproduces the LASA median ROR (14.5)", 14.47, _a["E1_LASA_median_ROR"], tol=0.005)
    check("PT fidelity flag set by the script", True, _v["fidelity_42PT_arm_reproduces_frozen_primary"])
    # the sensitivity itself
    check("PT sensitivity: expanded ME report space (1,228,032)", 1228032, _z["ME_report_space"])
    check("PT sensitivity: ME report space grows 33.6%", 33.6, _v["ME_space_growth_pct"], tol=0.05)
    check("PT sensitivity: reporting signals 34 -> 31", 31, _z["E1_signals"])
    check("PT sensitivity: three timing/other signals are lost", 3, len(_v["E1_signals_lost"]))
    check("PT sensitivity: the lost signals are all timing/other", True,
          all(s.endswith("TimingOther") for s in _v["E1_signals_lost"]))
    check("PT sensitivity: no signal is gained", 0, len(_v["E1_signals_gained"]))
    check("PT sensitivity: LASA signal count unchanged (19)", 19, _z["E1_by_type"]["LASA"])
    check("PT sensitivity: wrong-route signal count unchanged (9)", 9, _z["E1_by_type"]["RouteError"])
    check("PT sensitivity: dosing remains the least disproportionate type", True,
          _v["dosing_remains_least_disproportionate"])
    check("PT sensitivity: LASA median ROR essentially unchanged (14.5)", 14.48, _z["E1_LASA_median_ROR"], tol=0.005)
    check("PT sensitivity: the fatal-signal SET is unchanged", True, _v["fatal_signal_set_unchanged"])
    check("PT sensitivity: fatal signals still 13", 13, _z["E2_fatal_signals"])
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] pt_expansion_sensitivity.json not found ({e})")

print("\n== 2.5c MedDRA 29.0 anchoring and six-arm taxonomy robustness (19_meddra_taxonomy.py) ==")
try:
    _tx = json.load(open(os.path.join(DATA, "taxonomy_arms.json")))
    _tc = json.load(open(os.path.join(DATA, "taxonomy_core.json")))
    _tm = _tx["_meta"]
    _cw = pd.read_csv(os.path.join(DATA, "meddra_crosswalk.csv"))
    _gp = pd.read_csv(os.path.join(DATA, "capture_gaps.csv"))
    # --- anchoring (Supplementary Table S21) ---
    check("MedDRA anchor: version is 29.0", "29.0", _tm["meddra_version"])
    check("MedDRA anchor: Medication errors SMQ code", "20000224", _tm["smq_code"])
    check("MedDRA anchor: SMQ narrow scope has 93 preferred terms", 93, _tm["smq_narrow_PT"])
    check("MedDRA anchor: SMQ broad scope has 137 preferred terms", 137, _tm["smq_broad_PT"])
    check("MedDRA anchor: the map has 42 entries", 42, _tm["n_map_terms"])
    check("MedDRA anchor: only 34 entries are operative (occur in the data)", 34, _tm["n_map_terms_with_data"])
    check("MedDRA anchor: 8 entries are not MedDRA 29.0 terms", 8, _tm["n_terms_not_in_meddra29"])
    check("MedDRA anchor: crosswalk covers all 42 entries", 42, len(_cw))
    check("MedDRA anchor: the 8 non-MedDRA entries are inert (zero reports)", 0,
          int(_cw[_cw.meddra29_status == "not a MedDRA 29.0 term"].n_reports.sum()))
    check("MedDRA anchor: 4 operative terms are SMQ-narrow", 4,
          int(((_cw.smq_medication_errors == "narrow") & (_cw.n_reports > 0)).sum()))
    check("MedDRA anchor: 29 operative terms are SMQ-broad", 29,
          int(((_cw.smq_medication_errors == "broad") & (_cw.n_reports > 0)).sum()))
    check("MedDRA anchor: 1 operative term is outside the SMQ (Extravasation)", 1,
          int(((_cw.smq_medication_errors == "outside") & (_cw.n_reports > 0)).sum()))
    # --- capture gaps (Supplementary Table S21b) ---
    check("Capture gaps: exactly two exist", 2, _tm["n_capture_gaps"])
    check("Capture gaps: two rows deposited", 2, len(_gp))
    check("Capture gaps: 31,674 reports affected", 31674, _tm["capture_gap_reports"])
    check("Capture gaps: Drug administration error accounts for 25,018", 25018,
          int(_gp[_gp.missing_term == "Drug administration error"].n_reports.iloc[0]))
    check("Capture gaps: inappropriate-age term accounts for 6,656", 6656,
          int(_gp[_gp.missing_term == "Product administered to patient of inappropriate age"].n_reports.iloc[0]))
    # --- fidelity of arm 1 on a second full download ---
    _a1 = _tx["1_frozen_hand_curated"]
    check("Taxonomy fidelity: arm 1 reproduces the frozen ME report space", 918917, _a1["ME"])
    check("Taxonomy fidelity: arm 1 reproduces the 34 reporting signals", 34, _a1["E1"])
    check("Taxonomy fidelity: arm 1 reproduces the 9/19/1/5 split",
          "{'RouteError': 9, 'LASA': 19, 'DoseError': 1, 'TimingOther': 5}", str(_a1["E1_by"]))
    check("Taxonomy fidelity: arm 1 reproduces the 13 death-vs-non-death signals", 13, _a1["E2"])
    check("Taxonomy fidelity flag set by the script", True, _tm["fidelity_arm1_reproduces_frozen"])
    # --- arm 2: repairing the capture gaps (Supplementary Table S22) ---
    _a2 = _tx["2_capture_gaps_repaired"]
    check("Taxonomy arm 2: ME report space 944,518", 944518, _a2["ME"])
    check("Taxonomy arm 2: reporting signals unchanged at 34", 34, _a2["E1"])
    check("Taxonomy arm 2: the 9/19/1/5 split is unchanged",
          "{'RouteError': 9, 'LASA': 19, 'DoseError': 1, 'TimingOther': 5}", str(_a2["E1_by"]))
    check("Taxonomy arm 2: the reporting-signal SET is unchanged", True,
          set(_a2["E1_cells"]) == set(_a1["E1_cells"]))
    check("Taxonomy arm 2: LASA median ROR unchanged (14.47)", 14.472, _a2["LASA_median_ROR"], tol=0.002)
    check("Taxonomy arm 2: death-vs-non-death signals 13 -> 14", 14, _a2["E2"])
    check("Taxonomy arm 2: the one added fatal signal is phenylephrine-timing/other",
          "['phenylephrine·TimingOther']", str(sorted(set(_a2["E2_cells"]) - set(_a1["E2_cells"]))))
    check("Taxonomy arm 2: no fatal signal is lost", 0, len(set(_a1["E2_cells"]) - set(_a2["E2_cells"])))
    # --- arms 3-5b and the invariant core ---
    check("Taxonomy arm 4: SMQ error space 2,636,248", 2636248, _tx["4_SMQ_medication_errors_space"]["ME"])
    check("Taxonomy arm 4: reporting signals still 34", 34, _tx["4_SMQ_medication_errors_space"]["E1"])
    check("Taxonomy arm 5a: reporting signals 29", 29, _tx["5a_MedDRA_hierarchy_structural"]["E1"])
    check("Taxonomy arm 5a: wrong-route falls to 6 under the structural definition", 6,
          _tx["5a_MedDRA_hierarchy_structural"]["E1_by"]["RouteError"])
    check("Taxonomy arm 5a: dosing rises to 4 under the structural definition", 4,
          _tx["5a_MedDRA_hierarchy_structural"]["E1_by"]["DoseError"])
    check("Taxonomy arm 5b: reporting signals 29", 29, _tx["5b_hierarchy_plus_wrong_product"]["E1"])
    check("Taxonomy: six arms were run", 6, _tc["n_arms"])
    check("Taxonomy: the LASA signal count is 19 in EVERY arm", True,
          set(_tc["LASA_signals_per_arm"].values()) == {19})
    check("Taxonomy: 26 reporting signals are common to all six arms", 26, len(_tc["E1_core"]))
    check("Taxonomy: the invariant core is 19 LASA / 6 route / 1 dosing",
          "{'DoseError': 1, 'LASA': 19, 'RouteError': 6}", str(dict(sorted(_tc["E1_core_by_type"].items()))))
    check("Taxonomy: 8 death-vs-non-death signals are common to all six arms", 8, len(_tc["E2_core"]))
    check("Taxonomy: both tranexamic-acid fatal signals are in the invariant core", True,
          {"tranexamic acid·LASA", "tranexamic acid·RouteError"} <= set(_tc["E2_core"]))
    check("Taxonomy: both fentanyl fatal signals are in the invariant core", True,
          {"fentanyl·RouteError", "fentanyl·DoseError"} <= set(_tc["E2_core"]))
except (FileNotFoundError, KeyError, IndexError) as e:
    print(f"  [SKIP] taxonomy_arms.json / taxonomy_core.json not found ({e})")

print("\n== 2.5d Perioperative-cohort proxy validation (20_cohort_validation.py) ==")
try:
    _cv = json.load(open(os.path.join(DATA, "cohort_validation.json")))
    _cs = json.load(open(os.path.join(DATA, "cohort_sensitivity.json")))
    _vd = pd.read_csv(os.path.join(DATA, "adjudication_verdicts.csv"))
    _cc = json.load(open(os.path.join(DATA, "cohort_validation_clinician.json")))
    _cd = pd.read_csv(os.path.join(DATA, "clinician_verdicts.csv"))
    _A = _cc["arm_A_algorithm_positive"]; _B = _cc["arm_B_algorithm_negative"]
    _mA = _cv["arm_A_algorithm_positive"]           # unassisted baseline round, retained as comparator
    # --- design and agreement (Supplementary Table S23) ---
    check("Adjudication: 200 cases sampled", 200, _cv["design"]["n_sampled"])
    check("Adjudication: 150 from the cohort, 50 from the excluded pool",
          "150/50", f"{_cv['design']['n_arm_A']}/{_cv['design']['n_arm_B']}")
    check("Adjudication: sampling frames were 2,605 and 5,243 reports",
          "2605/5243", f"{_cv['design']['n_pool_positive']}/{_cv['design']['n_pool_negative']}")
    check("Adjudication: 600 primary author-verified verdicts deposited", 600, int(len(_cd)))
    check("Adjudication: 200 distinct cases in the primary verdicts", 200, int(_cd.case_id.nunique()))
    check("Adjudication: three independent specialty-lens passes", 3, _cc["n_adjudicators"])
    check("Adjudication: 155 of 200 cases unanimous", 155, _cc["unanimous"])
    check("Adjudication: the single three-way split was arbitrated (0 left unresolved)", 0, _cc["ties_needing_arbiter"])
    _arb = pd.read_csv(os.path.join(DATA, "clinician_arbitration.csv"))
    check("Adjudication: fourth tie-breaker arbitration deposited for 1 case", 1, len(_arb))
    check("Adjudication: the arbiter returned indeterminate for C003", "indeterminate",
          str(_arb.iloc[0].verdict).strip().lower())
    check("Adjudication: C003 carries the arbitrated verdict in the consensus",
          "arbitrated", str(pd.read_csv(os.path.join(DATA, "clinician_consensus.csv")).set_index("case_id").loc["C003"].agreement))
    check("Adjudication: Fleiss kappa 0.76", 0.7637, _cc["agreement"]["fleiss_kappa"], tol=0.001)
    check("Adjudication: pairwise Cohen kappa range 0.70-0.88", "0.697-0.879",
          f"{min(_cc['agreement']['pairwise_cohen_kappa'].values())}-{max(_cc['agreement']['pairwise_cohen_kappa'].values())}")
    check("Adjudication (baseline comparator): 600 unassisted baseline verdicts deposited", 600,
          int((_vd.adjudicator != "ARB").sum()))
    check("Adjudication (baseline comparator): Fleiss kappa 0.955", 0.955,
          _cv["agreement"]["fleiss_kappa"], tol=0.001)
    # --- the headline validity numbers (primary author-verified round) ---
    check("Cohort PPV: conservative 32.0%", 32.0, _A["PPV_conservative"][0], tol=0.05)
    check("Cohort PPV: conservative 95% CI 25.1-39.8",
          "25.1-39.8", f"{_A['PPV_conservative'][1]}-{_A['PPV_conservative'][2]}")
    check("Cohort PPV: determinate cases 73.8%", 73.8, _A["PPV_determinate"][0], tol=0.05)
    check("Cohort validation: 48 adjudicated perioperative", 48, _A["perioperative"])
    check("Cohort validation: 17 adjudicated not perioperative", 17, _A["not_perioperative"])
    check("Cohort validation: 85 indeterminate (56.7%)", 56.7, _A["indeterminate_pct"], tol=0.05)
    check("Cohort validation: contradicted fraction 11.3%", 11.3,
          round(100 * _A["not_perioperative"] / _A["n"], 1), tol=0.05)
    check("Cohort validation: the filter wrongly excludes 10.0% of arm B", 10.0,
          _cc["arm_B_false_negative_rate"][0], tol=0.05)
    check("Cohort validation: 5 of the 50 excluded reports were perioperative", 5, _B["perioperative"])
    # --- the failure is one drug ---
    check("Cohort PPV: epinephrine 4.8%", 4.8, _cc["by_drug"]["epinephrine"]["PPV_conservative"][0], tol=0.05)
    check("Cohort PPV: epinephrine is 63 of the 150 sampled", 63, _cc["by_drug"]["epinephrine"]["n"])
    check("Cohort PPV: only 3 epinephrine reports are perioperative", 3,
          _cc["by_drug"]["epinephrine"]["perioperative"])
    check("Cohort PPV: fentanyl 17.6%", 17.6, _cc["by_drug"]["fentanyl"]["PPV_conservative"][0], tol=0.05)
    check("Cohort PPV: tranexamic acid 70.0%", 70.0,
          _cc["by_drug"]["tranexamic acid"]["PPV_conservative"][0], tol=0.05)
    check("Cohort PPV: no tranexamic-acid report was contradicted", 0,
          _cc["by_drug"]["tranexamic acid"]["not_perioperative"])
    check("Cohort PPV: no ropivacaine report was contradicted", 0,
          _cc["by_drug"]["ropivacaine"]["not_perioperative"])
    check("Cohort PPV: excluding epinephrine, conservative 51.7%", 51.7,
          _cc["excluding_epinephrine"]["PPV_conservative"][0], tol=0.05)
    check("Cohort PPV: excluding epinephrine, determinate 86.5%", 86.5,
          _cc["excluding_epinephrine"]["PPV_determinate"][0], tol=0.05)
    check("Cohort PPV: headline drugs, conservative 66.0%", 66.0,
          _cc["headline_seven_drugs"]["PPV_conservative"][0], tol=0.05)
    check("Cohort PPV: headline drugs, determinate 94.6%", 94.6,
          _cc["headline_seven_drugs"]["PPV_determinate"][0], tol=0.05)
    check("Cohort PPV: only 2 of 53 headline-drug reports contradicted", 2,
          _cc["headline_seven_drugs"]["not_perioperative"])
    check("Table 1 drug set: conservative PPV 57.1%", 57.1,
          _cc["table1_priority_drugs"]["PPV_conservative"][0], tol=0.05)
    check("Table 1 drug set: determinate PPV 91.4%", 91.4,
          _cc["table1_priority_drugs"]["PPV_determinate"][0], tol=0.05)
    check("Table 1 drug set: 3 of 56 positively contradicted", 3,
          _cc["table1_priority_drugs"]["not_perioperative"])
    check("Cohort PPV: LASA is the best-classified error type (78.6% determinate)", 78.6,
          _cc["by_error_type"]["LASA"]["PPV_determinate"][0], tol=0.05)
    check("Cohort PPV: timing/other is the worst-classified type (66.7% determinate)", 66.7,
          _cc["by_error_type"]["TimingOther"]["PPV_determinate"][0], tol=0.05)
    # --- primary author-verified versus unassisted baseline comparator ---
    _vm = _cc["versus_model_adjudication"]
    check("Primary vs baseline comparator: identical verdict in 166 of 200", 166, _vm["identical_verdicts"])
    check("Primary vs baseline comparator: raw agreement 83.0%", 83.0, _vm["raw_agreement"][0], tol=0.05)
    check("Primary vs baseline comparator: no directional contradiction (periop vs not-periop)", 0,
          _vm["cross_tab"]["clinician=perioperative|model=not_perioperative"])
    check("Primary vs baseline comparator: no directional contradiction (not-periop vs periop)", 0,
          _vm["cross_tab"]["clinician=not_perioperative|model=perioperative"])
    check("Primary vs baseline comparator: baseline resolved 27 primary-indeterminate cases to not-perioperative", 27,
          _vm["cross_tab"]["clinician=indeterminate|model=not_perioperative"])
    check("Cohort PPV (baseline comparator): conservative 34.0%", 34.0, _mA["PPV_conservative"][0], tol=0.05)
    check("Cohort PPV (baseline comparator): determinate 54.3%", 54.3, _mA["PPV_determinate"][0], tol=0.05)
    # --- consequences (Supplementary Table S24) ---
    check("Cohort sensitivity: arm 0 reproduces the 34 reporting signals", 34, _cs["0_primary"]["E1"])
    check("Cohort sensitivity: dropping epinephrine leaves 31 signals", 31, _cs["1_drop_epinephrine"]["E1"])
    check("Cohort sensitivity: dropping epinephrine costs no other reporting signal", 0,
          len(_cs["1_drop_epinephrine"]["collateral_E1_losses"]))
    check("Cohort sensitivity: dropping epinephrine costs no other fatal signal", 0,
          len(_cs["1_drop_epinephrine"]["collateral_E2_losses"]))
    check("Cohort sensitivity: dropping epinephrine + fentanyl leaves 29 signals", 29,
          _cs["2_drop_epinephrine_and_fentanyl"]["E1"])
    check("Cohort sensitivity: dropping both costs no other reporting signal", 0,
          len(_cs["2_drop_epinephrine_and_fentanyl"]["collateral_E1_losses"]))
    check("Cohort sensitivity: LASA median ROR rises to 16.19 without epinephrine", 16.19,
          _cs["1_drop_epinephrine"]["LASA_median_ROR"], tol=0.01)
    check("Cohort sensitivity: LASA median ROR rises to 17.91 without both", 17.91,
          _cs["2_drop_epinephrine_and_fentanyl"]["LASA_median_ROR"], tol=0.01)
    check("Cohort sensitivity: 38,112 reports carry an explicit procedural indication", 38112,
          _cs["_meta"]["n_reports_with_explicit_procedural_indication"])
    _p3 = _cs["3_explicit_procedural_indication"]
    check("Cohort sensitivity: high-specificity cohort holds 18,829 reports", 18829, _p3["cohort_reports"])
    check("Cohort sensitivity: high-specificity cohort yields 12 reporting signals", 12, _p3["E1"])
    check("Cohort sensitivity: high-specificity split is 6 route / 6 LASA / 0 dosing / 0 timing",
          "{'RouteError': 6, 'LASA': 6, 'DoseError': 0, 'TimingOther': 0}", str(_p3["E1_by"]))
    check("Cohort sensitivity: high-specificity LASA median ROR 23.41", 23.41,
          _p3["LASA_median_ROR"], tol=0.01)
    check("Cohort sensitivity: tranexamic acid-LASA survives in the high-specificity cohort", True,
          "tranexamic acid·LASA" in _p3["E1_cells"] and "tranexamic acid·LASA" in _p3["E2_cells"])
    check("Cohort sensitivity: both tranexamic-acid signals survive dropping epinephrine + fentanyl", True,
          {"tranexamic acid·LASA", "tranexamic acid·RouteError"} <=
          set(_cs["2_drop_epinephrine_and_fentanyl"]["E1_cells"]) and
          {"tranexamic acid·LASA", "tranexamic acid·RouteError"} <=
          set(_cs["2_drop_epinephrine_and_fentanyl"]["E2_cells"]))
except (FileNotFoundError, KeyError, IndexError) as e:
    print(f"  [SKIP] cohort_validation.json / cohort_sensitivity.json not found ({e})")

# ---- additional manuscript numbers ----
print("\n== 3.4b Taxonomy: dosing never exceeds 4 signals against a LASA count of 19 (Section 3.4, Table S22) ==")
try:
    _ta = json.load(open(os.path.join(DATA, "taxonomy_arms.json")))
    _arms = [k for k in _ta if k != "_meta"]
    _dose = [_ta[a]["E1_by"]["DoseError"] for a in _arms]
    _lasa = [_ta[a]["E1_by"]["LASA"] for a in _arms]
    check("Taxonomy: max dosing signal count across the six arms is 4", 4, max(_dose))
    check("Taxonomy: LASA count is 19 in every one of the six arms", True, set(_lasa) == {19})
    check("Taxonomy: dosing is the least or second-least type in every arm", True,
          all(sorted([_ta[a]["E1_by"][k] for k in ("RouteError","LASA","DoseError","TimingOther")])
              .index(_ta[a]["E1_by"]["DoseError"]) <= 1 for a in _arms))
except (FileNotFoundError, KeyError) as e:
    print(f"  [SKIP] taxonomy_arms.json not usable ({e})")

print("\n== 3.4c E-values: fentanyl values excluded from the stated range; OR-scale caveat (Section 3.4, Table S14) ==")
try:
    _ev = pd.read_csv(os.path.join(DATA, "evalues.csv"))
    _fr = _ev[(_ev.drug == "fentanyl") & (_ev.error_cat == "RouteError")].iloc[0]
    _fd = _ev[(_ev.drug == "fentanyl") & (_ev.error_cat == "DoseError")].iloc[0]
    check("E-value: set-aside fentanyl wrong-route point estimate 419.6", 419.6,
          float(_fr.E_value_point), tol=0.05)
    check("E-value: set-aside fentanyl dosing point estimate 19.6", 19.6,
          float(_fd.E_value_point), tol=0.05)
    _nf = _ev[_ev.drug != "fentanyl"]
    check("E-value: 11 candidate signals span 4.7-52.9 (point)", "4.7-52.9",
          f"{round(float(_nf.E_value_point.min()),1)}-{round(float(_nf.E_value_point.max()),1)}")
    check("E-value: 11 candidate signals span 2.5-14.9 (CI bound)", "2.5-14.9",
          f"{round(float(_nf.E_value_CIlow.min()),1)}-{round(float(_nf.E_value_CIlow.max()),1)}")
    # baseline death risk in the ME report space, back-solved from ROR_death (stated as ~2.8%)
    _b = []
    for _r in dth[dth.n_reports >= 20].itertuples():
        if _r.n_death == 0 or _r.ROR_death <= 0: continue
        _oe = _r.n_death / (_r.n_reports - _r.n_death); _o = _oe / _r.ROR_death
        _b.append(_o / (1 + _o))
    check("E-value: baseline death risk of the ME report space is ~2.8%", 2.8,
          round(100 * float(np.median(_b)), 1), tol=0.1)
    # odds-to-risk-ratio conversion of the Table S14 tranexamic-acid wrong-route E-value
    _p0 = float(np.median(_b)); _t = _ev[(_ev.drug == "tranexamic acid") & (_ev.error_cat == "RouteError")].iloc[0]
    _rr = float(_t.adj_OR) / ((1 - _p0) + _p0 * float(_t.adj_OR))
    check("E-value: TXA wrong-route 10.4 becomes 9.2 on an odds-to-risk-ratio conversion", 9.2,
          round(_rr + math.sqrt(_rr * (_rr - 1)), 1), tol=0.05)
except (FileNotFoundError, KeyError, IndexError) as e:
    print(f"  [SKIP] evalues.csv not usable ({e})")

EXPECTED_CHECKS = 598
print(f"\n{'='*54}\nTOTAL {N} checks | {N-len(FAILS)} PASS | {len(FAILS)} FAIL")
if FAILS:
    print("FAILED:", "; ".join(FAILS)); sys.exit(1)
if N != EXPECTED_CHECKS:
    print(f"CHECK-COUNT MISMATCH: {N} ran, EXPECTED_CHECKS={EXPECTED_CHECKS} (missing frozen artifact, or the\n"
          f"constant was not updated after adding checks). Not a valid pass."); sys.exit(3)
print(f"ALL {N} HEADLINE NUMBERS REPRODUCE FROM FROZEN DATA ✓"); sys.exit(0)
