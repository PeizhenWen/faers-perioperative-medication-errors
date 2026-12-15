#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""18_pt_expansion_sensitivity.py — sensitivity of the whole signal set to the error-term taxonomy.

WHY THIS EXISTS
---------------
The primary analysis types errors with a hand-curated 42-preferred-term (PT) map (Supplementary
Tables S1-S2; anchored to MedDRA 29.0 in Supplementary Table S21). Supplementary Table S5 lists seven
high-frequency candidate PTs outside that map. Six of the seven fall in the dosing/timing families,
the families the paper concludes are not the perioperative priority, so that conclusion is re-derived
here under the expanded taxonomy.

WHAT IT NEEDS (important)
-------------------------
The seven candidate PTs are NOT captured by the deposited extract: `02a_download_parse.py` filters
the reaction file to `config.BROAD_ERROR_PTS`, and these seven terms are outside that set. Running
this script therefore requires a RE-EXTRACTION:

    1. add the seven PTs to `BROAD_ERROR_PTS` in `config.py` (they are listed in ADD7 below);
    2. `FAERS_WORK=/path/to/expanded_work python 02a_download_parse.py`   (54 quarters, ~1.5 h);
    3. `FAERS_WORK=/path/to/expanded_work python 18_pt_expansion_sensitivity.py`.

The frozen result of that run is deposited as `pt_expansion_sensitivity.json` and every number it
contains is gated by `run_all_checks.py`, so the finding can be checked offline without the
re-extraction.

FIDELITY CHECK BUILT IN
-----------------------
The script computes BOTH arms on the same re-extracted data. The 42-PT arm must reproduce the
frozen primary analysis exactly (918,917 medication-error reports; 34 reporting signals split
9/19/1/5; 13 death-versus-non-death signals). It does - which independently validates the whole
pipeline against a fresh download of the raw FAERS files.

Reporting signals only - not incidence, risk or causal effects.

Data in : FAERS quarterly extracts re-parsed with the expanded PT capture set
Data out: pt_expansion_sensitivity.json
"""
import os, sys, json, importlib.util
import numpy as np, pandas as pd
from scipy.stats import gamma as gammadist

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("OUTDIR", HERE)
spec = importlib.util.spec_from_file_location("mod02b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)
DRUG_PANEL = b.DRUG_PANEL; CATS = b.CATS

# Supplementary Table S5, disposition = "ADD (submission version)"
ADD7 = {
    "INAPPROPRIATE SCHEDULE OF PRODUCT ADMINISTRATION": "TimingOther",
    "INAPPROPRIATE SCHEDULE OF DRUG ADMINISTRATION":    "TimingOther",
    "INCORRECT PRODUCT ADMINISTRATION DURATION":        "TimingOther",
    "PRODUCT ADMINISTRATION INTERRUPTED":               "TimingOther",
    "PRODUCT DOSE OMISSION":                            "DoseError",
    "PRODUCT DOSE OMISSION IN ERROR":                   "DoseError",
    "INJECTION SITE EXTRAVASATION":                     "RouteError",
}


def ebgm(obs, E):
    obs = np.asarray(obs, float); E = np.asarray(E, float).clip(1e-6)
    rr = obs.clip(0.5) / E
    al = rr.mean() ** 2 / rr.var() if rr.var() > 0 else 1.0
    be = rr.mean() / rr.var() if rr.var() > 0 else 1.0
    return np.round((al + obs) / (be + E), 2), np.round(gammadist.ppf(0.05, al + obs, scale=1 / (be + E)), 2)


def grid_E1(drug_sets, cat_sets, N):
    rows = []
    for d in DRUG_PANEL:
        D = drug_sets[d]; dt = len(D)
        for c in CATS:
            E = cat_sets[c]; a = len(D & E); bb = dt - a; cc = len(E) - a; dd = N - a - bb - cc
            s = b.stats2x2(a, bb, cc, dd)
            rows.append(dict(drug=d, error_cat=c, a=a, ROR=round(s["ROR"], 3), ROR_lo=round(s["ROR_lo"], 3),
                             IC025=round(s["IC025"], 3), E_exp=round(s["E"], 4), chi2_p=b.chi2_p(s["chi2"])))
    df = pd.DataFrame(rows); df["p_BH"] = b.bh(df["chi2_p"].values)
    df["EBGM_gps"], df["EB05_gps"] = ebgm(df["a"].values, df["E_exp"].values)
    df["signal"] = ((df.ROR_lo > 1) & (df.a >= 3) & (df.IC025 > 0) & (df.p_BH < 0.05)).astype(int)
    return df


def grid_E2(drug_sets, cat_sets, ME, death):
    rows = []
    for d in DRUG_PANEL:
        for c in CATS:
            combo = drug_sets[d] & cat_sets[c]
            a = len(combo & death); n = len(combo)
            if n < 3:
                continue
            bb = n - a
            cc = len(ME & death) - a; dd = len(ME) - len(ME & death) - bb
            s = b.stats2x2(a, bb, cc, dd)
            rows.append(dict(drug=d, error_cat=c, n_reports=n, n_death=a, ROR_death=round(s["ROR"], 2),
                             ROR_death_lo=round(s["ROR_lo"], 2), chi2_p=b.chi2_p(s["chi2"])))
    df = pd.DataFrame(rows); df["p_BH"] = b.bh(df["chi2_p"].values)
    df["signal_death"] = ((df.ROR_death_lo > 1) & (df.n_death >= 3) & (df.p_BH < 0.05)).astype(int)
    return df


def main():
    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted); keep_pids = set(keep["primaryid"]); N = len(keep_pids)
    for df in (drug, reac, outc): df["primaryid"] = b.to_int(df["primaryid"])
    drug = drug[drug["primaryid"].isin(keep_pids)]
    reac = reac[reac["primaryid"].isin(keep_pids)]
    outc = outc[outc["primaryid"].isin(keep_pids)]
    death = set(outc[outc["outc_cod"] == "DE"]["primaryid"]) & keep_pids

    MAP42 = dict(b.CLEAN_PT2CAT)
    MAP49 = dict(MAP42); MAP49.update(ADD7)
    assert len(MAP42) == 42 and len(MAP49) == 49, (len(MAP42), len(MAP49))
    pu = reac["pt"].astype(str).str.upper()
    missing = [p for p in ADD7 if (pu == p).sum() == 0]
    if missing:
        sys.exit("FATAL: the expanded PTs are absent from this extract — re-run 02a with the "
                 "expanded BROAD_ERROR_PTS first (see the module docstring). Missing: %s" % missing)

    drug_ps = drug[drug["role_cod"] == "PS"]
    pid_ps = {d: set(drug_ps[drug_ps["drug"] == d]["primaryid"]) & keep_pids for d in DRUG_PANEL}
    periop = {}
    for (pid, dn), g in drug_ps.groupby(["primaryid", "drug"]):
        if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist()):
            periop.setdefault(dn, set()).add(pid)
    abuse = b.load_abuse_pids(keep_pids)
    MAIN = {d: (pid_ps[d] - abuse) & (periop.get(d, set()) - abuse) for d in DRUG_PANEL}

    res = {"add7_preferred_terms": ADD7,
           "note": "Reporting signals only. The 42-PT arm is the frozen primary taxonomy; the 49-PT arm "
                   "adds the seven Supplementary Table S5 candidates. Both arms are computed on the same "
                   "re-extracted data, so the 42-PT arm doubles as a fidelity check of the whole pipeline "
                   "against a fresh download of the raw FAERS files."}
    for tag, MP in (("map42_primary", MAP42), ("map49_expanded", MAP49)):
        rc = reac.assign(cat=pu.map(MP)).dropna(subset=["cat"])
        pid_all = rc.groupby("primaryid")["cat"].apply(set).to_dict()
        excl = {p: sorted(cs, key=lambda c: b.CAT_PRIORITY[c])[0] for p, cs in pid_all.items()}
        sets = {c: set(p for p, cc in excl.items() if cc == c) for c in CATS}
        ME = set(pid_all.keys())
        g1 = grid_E1(MAIN, sets, N); g2 = grid_E2(MAIN, sets, ME, death)
        res[tag] = {
            "n_PT": len(MP), "ME_report_space": len(ME),
            "E1_signals": int(g1.signal.sum()),
            "E1_by_type": {c: int(g1[g1.error_cat == c].signal.sum()) for c in CATS},
            "E1_cells": sorted(f"{r.drug}·{r.error_cat}" for r in g1[g1.signal == 1].itertuples()),
            "E1_LASA_median_ROR": round(float(g1[(g1.error_cat == "LASA") & (g1.signal == 1)].ROR.median()), 2),
            "E2_fatal_signals": int(g2.signal_death.sum()),
            "E2_by_type": {c: int(g2[g2.error_cat == c].signal_death.sum()) for c in CATS},
            "E2_cells": sorted(f"{r.drug}·{r.error_cat}" for r in g2[g2.signal_death == 1].itertuples()),
            "E2_nonfentanyl_fatal": int(g2[(g2.signal_death == 1) & (g2.drug != "fentanyl")].shape[0]),
        }
    a, z = res["map42_primary"], res["map49_expanded"]
    res["verdict"] = {
        "fidelity_42PT_arm_reproduces_frozen_primary": bool(
            a["ME_report_space"] == 918917 and a["E1_signals"] == 34 and a["E2_fatal_signals"] == 13
            and a["E1_by_type"] == {"RouteError": 9, "LASA": 19, "DoseError": 1, "TimingOther": 5}),
        "ME_space_growth_pct": round(100 * (z["ME_report_space"] - a["ME_report_space"]) / a["ME_report_space"], 1),
        "E1_signals_lost": sorted(set(a["E1_cells"]) - set(z["E1_cells"])),
        "E1_signals_gained": sorted(set(z["E1_cells"]) - set(a["E1_cells"])),
        "E2_signals_lost": sorted(set(a["E2_cells"]) - set(z["E2_cells"])),
        "E2_signals_gained": sorted(set(z["E2_cells"]) - set(a["E2_cells"])),
        "LASA_count_unchanged": a["E1_by_type"]["LASA"] == z["E1_by_type"]["LASA"],
        "route_count_unchanged": a["E1_by_type"]["RouteError"] == z["E1_by_type"]["RouteError"],
        "dosing_remains_least_disproportionate": z["E1_by_type"]["DoseError"] == min(z["E1_by_type"].values()),
        "fatal_signal_set_unchanged": set(a["E2_cells"]) == set(z["E2_cells"]),
    }
    json.dump(res, open(os.path.join(OUT, "pt_expansion_sensitivity.json"), "w"), ensure_ascii=False, indent=2)
    print(json.dumps(res["verdict"], ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
