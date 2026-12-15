#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 6b: robustness.
  A. Vibration of effects: the headline signals are recomputed across a grid of defensible analytic
     specifications, so stability across the grid rather than one chosen definition carries the claim.
     Axes: route (narrow/broad) x suspect role (PS / PS+SS) x indication filter (on/off) x continuity
     correction (Haldane always / only when a cell is zero) x minimum reports (3/5) = 32 specifications.
     Targets: ROR for tranexamic acid-route, tranexamic acid-LASA, rocuronium-LASA, vecuronium-LASA,
     and the LASA signal count.
  B. VanderWeele E-values for the fatal odds ratios (point estimate and 95% CI bound), quantifying how
     strong an unmeasured confounder would have to be to explain a signal away.
Definitions reused from 02b via importlib. Outputs: vibration_effects.csv, evalues.csv.
"""
import os, importlib.util, math, json
import numpy as np, pandas as pd
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = HERE
spec = importlib.util.spec_from_file_location("b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)
DP = b.DRUG_PANEL; CATS = b.CATS

def ror(a, bb, c, d, cc="zero"):
    a, bb, c, d = float(a), float(bb), float(c), float(d)
    if cc == "always" or min(a, bb, c, d) == 0:
        a, bb, c, d = a + 0.5, bb + 0.5, c + 0.5, d + 0.5
    r = (a * d) / (bb * c); se = math.sqrt(1/a + 1/bb + 1/c + 1/d)
    return r, math.exp(math.log(r) - 1.96*se), math.exp(math.log(r) + 1.96*se)

def evalue(rr):
    """VanderWeele E-value. The adjusted odds ratio is treated as a risk ratio: a close approximation at
    the ~2.8% baseline death risk of the medication-error report space, though it overstates the
    E-value for the largest odds ratios. Stated as such in the manuscript and in Table S14."""
    rr = float(rr)
    if rr < 1: rr = 1/rr
    return rr + math.sqrt(rr * (rr - 1))

def main():
    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted); kp = set(keep["primaryid"]); N = len(kp)
    for df in (drug, reac, outc): df["primaryid"] = b.to_int(df["primaryid"])
    drug = drug[drug.primaryid.isin(kp)]; reac = reac[reac.primaryid.isin(kp)]; outc = outc[outc.primaryid.isin(kp)]
    death = set(outc[outc.outc_cod == "DE"]["primaryid"]) & kp

    reac["cat"] = reac["pt"].str.upper().map(b.CLEAN_PT2CAT); rc = reac.dropna(subset=["cat"])
    pca = rc.groupby("primaryid")["cat"].apply(set).to_dict()
    pce = {p: sorted(cs, key=lambda c: b.CAT_PRIORITY[c])[0] for p, cs in pca.items()}
    excl = {c: set(p for p, cc in pce.items() if cc == c) for c in CATS}
    ME = set(pca.keys())
    abuse = b.load_abuse_pids(kp)

    # pre-compute the perioperative sets (one for PS, one for PS+SS)
    dps = drug[drug.role_cod == "PS"]
    periop_ps = set(p for p, g in dps.groupby("primaryid")
                    if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist())) & kp
    periop_all = set(p for p, g in drug.groupby("primaryid")
                     if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist())) & kp
    ps_sets = {d: set(dps[dps.drug == d]["primaryid"]) & kp for d in DP}
    all_sets = {d: set(drug[drug.drug == d]["primaryid"]) & kp for d in DP}

    def cohort(route, role, ab):
        base = ps_sets if role == "PS" else all_sets
        per = periop_ps if role == "PS" else periop_all
        drugset = {d: base[d] - (abuse if ab else set()) for d in DP}
        per2 = (per - abuse) if ab else per
        if route == "narrow":
            return {d: drugset[d] & per2 for d in DP}
        return drugset  # broad = all routes

    TARGETS = [("tranexamic acid", "RouteError"), ("tranexamic acid", "LASA"),
               ("rocuronium", "LASA"), ("vecuronium", "LASA")]
    rows = []
    for route, role, ab, cc, minr in product(["narrow", "broad"], ["PS", "PSSS"],
                                             [True, False], ["zero", "always"], [3, 5]):
        MAIN = cohort(route, role, ab)
        # LASA signal count under this specification
        lasa_sig = 0
        for d in DP:
            D = MAIN[d]; E = excl["LASA"]; a = len(D & E)
            if a < minr: continue
            bb = len(D) - a; c = len(E) - a; dd = N - a - bb - c
            r, lo, hi = ror(a, bb, c, dd, cc)
            ic = math.log2((a + 0.5) / (((len(D))*(len(E))/N) + 0.5))
            # As stated in the manuscript: the LASA count uses the lower credibility bound IC025,
            # not the IC point estimate.
            ic025 = ic - 3.3*(a + 0.5)**-0.5 - 2*(a + 0.5)**-1.5
            if lo > 1 and ic025 > 0: lasa_sig += 1
        rec = dict(route=route, role=role, abuse_filter=ab, continuity=cc, min_reports=minr, LASA_signals=lasa_sig)
        for d, c in TARGETS:
            D = MAIN[d]; E = excl[c]; a = len(D & E); bb = len(D) - a; cnt = len(E) - a; dd = N - a - bb - cnt
            if a == 0: rec[f"{d[:4]}_{c[:4]}_ROR"] = None; continue
            r, lo, hi = ror(a, bb, cnt, dd, cc)
            rec[f"{d[:4]}_{c[:4]}_ROR"] = round(r, 2)
            rec[f"{d[:4]}_{c[:4]}_sig"] = int(lo > 1 and a >= minr)
        rows.append(rec)
    V = pd.DataFrame(rows)
    V.to_csv(os.path.join(OUT, "vibration_effects.csv"), index=False)

    # ---------- Leave-one-year (notoriety / Weber-effect) re-estimation ----------
    # Leave-one-year re-estimation on the main cohort: stability shows the signal is not produced by
    # a single year's surge in reporting.
    from collections import Counter
    yr = dict(zip(keep["primaryid"], pd.to_numeric(keep["fda_dt"].str[:4], errors="coerce")))
    ycount = Counter(y for y in yr.values() if pd.notna(y))
    MAINc = cohort("narrow", "PS", True)
    years = [y for y in range(2013, 2026)]
    lyrows = []
    for d, c in TARGETS:
        D = MAINc[d]; E = excl[c]; combo = D & E
        cy = Counter(yr.get(p) for p in combo); dy = Counter(yr.get(p) for p in D); ey = Counter(yr.get(p) for p in E)
        rors = []
        for Y in years:
            a = len(combo) - cy.get(Y, 0); dt = len(D) - dy.get(Y, 0)
            et = len(E) - ey.get(Y, 0); NY = N - ycount.get(Y, 0)
            bb = dt - a; cc2 = et - a; dd = NY - a - bb - cc2
            if a < 3: continue
            r, lo, hi = ror(a, bb, cc2, dd)
            rors.append((Y, round(r, 2), round(lo, 2)))
        if rors:
            rr = [x[1] for x in rors]; los = [x[2] for x in rors]
            lyrows.append(dict(drug=d, error_cat=c, n_fits=len(rors),
                               ROR_min=min(rr), ROR_max=max(rr),
                               all_remain_signal=int(all(l > 1 for l in los))))
    LY = pd.DataFrame(lyrows)
    LY.to_csv(os.path.join(OUT, "leave_one_year.csv"), index=False)
    print("\n=== Leave-one-year (headline signals) ===")
    print(LY.to_string(index=False))

    # median, range and share-still-a-signal for each target across the 32 specifications
    print("=== vibration of effects (32 specifications) ===")
    summ = {}
    for d, c in TARGETS:
        col = f"{d[:4]}_{c[:4]}_ROR"; sc = f"{d[:4]}_{c[:4]}_sig"
        v = V[col].dropna()
        pct_sig = round(100 * V[sc].mean(), 0)
        summ[f"{d}·{c}"] = dict(median=round(float(v.median()), 1), lo=round(float(v.min()), 1),
                                hi=round(float(v.max()), 1), pct_specs_signal=pct_sig)
        print(f"  {d}·{c}: ROR median {v.median():.1f} [{v.min():.1f}-{v.max():.1f}], signal in {pct_sig:.0f}% of specs")
    print(f"  LASA signal count across specs: median {V.LASA_signals.median():.0f} [{V.LASA_signals.min()}-{V.LASA_signals.max()}]")
    summ["LASA_signal_count"] = dict(median=int(V.LASA_signals.median()), lo=int(V.LASA_signals.min()), hi=int(V.LASA_signals.max()))

    # ---------- B. E-values ----------
    lg = pd.read_csv(os.path.join(OUT, "logistic_death_stage2.csv"))
    ds = pd.read_csv(os.path.join(OUT, "death_signals_stage2.csv"))
    lg = lg.merge(ds[["drug", "error_cat", "signal_death"]], on=["drug", "error_cat"], how="left")
    ev = lg[lg.signal_death == 1].copy()
    ev["E_value_point"] = ev["adj_OR"].apply(evalue).round(1)
    ev["E_value_CIlow"] = ev["adj_lo"].apply(lambda x: round(evalue(x), 1) if pd.notna(x) and x > 1 else None)
    ev = ev[["drug", "error_cat", "adj_OR", "adj_lo", "E_value_point", "E_value_CIlow"]].sort_values("adj_OR", ascending=False)
    ev.to_csv(os.path.join(OUT, "evalues.csv"), index=False)
    print("\n=== E-values (adjusted fatal OR) ===")
    print(ev.to_string(index=False))

    json.dump({"vibration": summ}, open(os.path.join(OUT, "robustness_summary.json"), "w"), ensure_ascii=False, indent=2)
    print("\nsaved vibration_effects.csv, evalues.csv, robustness_summary.json")

if __name__ == "__main__":
    main()
