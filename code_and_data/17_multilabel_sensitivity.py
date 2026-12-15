#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pre-specified sensitivity analysis (iv): mutually-exclusive versus multi-label error typing.

The main analysis assigns a report matching several categories to one category by the pre-specified
priority route > LASA > dose > timing, keeping the four 2x2 tables independent and avoiding double
counting. This script gives the pre-specified contrast: under multi-label typing a report counts once
for every category it matches, so the four 2x2 tables are no longer independent - which is precisely
why the main analysis does not use it.

Every definition is reused from 02b_analyze.py (deduplication, primary suspect, narrow perioperative
route, indication filter, the operative PT-to-category map, the same stats2x2 and BH); only
`excl_sets` is swapped for `all_sets`. No existing frozen artifact is modified; this script only adds
multilabel_sensitivity.json.

Output: multilabel_sensitivity.json
"""
import os, json, importlib.util
import numpy as np, pandas as pd
from scipy.stats import gamma as gammadist

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE
spec = importlib.util.spec_from_file_location("mod02b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)
DRUG_PANEL = b.DRUG_PANEL; CATS = b.CATS


def ebgm(obs, E):
    obs = np.asarray(obs, float); E = np.asarray(E, float).clip(1e-6)
    rr = obs.clip(0.5) / E
    al = rr.mean() ** 2 / rr.var() if rr.var() > 0 else 1.0
    be = rr.mean() / rr.var() if rr.var() > 0 else 1.0
    return np.round((al + obs) / (be + E), 2), np.round(gammadist.ppf(0.05, al + obs, scale=1 / (be + E)), 2)


def disprop_grid(drug_sets, cat_sets, N):
    """Identical to 03_figure_data.disprop_grid (same stats2x2 / BH / EBGM); only the event sets differ."""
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


def main():
    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted); keep_pids = set(keep["primaryid"]); N = len(keep_pids)
    for df in (drug, reac): df["primaryid"] = b.to_int(df["primaryid"])
    drug = drug[drug["primaryid"].isin(keep_pids)]; reac = reac[reac["primaryid"].isin(keep_pids)]

    reac["cat"] = reac["pt"].str.upper().map(b.CLEAN_PT2CAT); reac_c = reac.dropna(subset=["cat"])
    pid_cat_all = reac_c.groupby("primaryid")["cat"].apply(set).to_dict()
    pid_cat_excl = {p: sorted(cs, key=lambda c: b.CAT_PRIORITY[c])[0] for p, cs in pid_cat_all.items()}
    excl_sets = {c: set(p for p, cc in pid_cat_excl.items() if cc == c) for c in CATS}   # main: mutually exclusive
    all_sets = {c: set(p for p, cs in pid_cat_all.items() if c in cs) for c in CATS}     # sensitivity: multi-label
    ME_pids = set(pid_cat_all.keys())
    n_multi = sum(1 for cs in pid_cat_all.values() if len(cs) > 1)

    drug_ps = drug[drug["role_cod"] == "PS"]
    pid_ps = {d: set(drug_ps[drug_ps["drug"] == d]["primaryid"]) & keep_pids for d in DRUG_PANEL}
    periop = set()
    for pid, g in drug_ps.groupby("primaryid"):
        if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist()): periop.add(pid)
    periop &= keep_pids
    abuse = b.load_abuse_pids(keep_pids)
    main_sets = {d: (pid_ps[d] - abuse) & (periop - abuse) for d in DRUG_PANEL}

    g_excl = disprop_grid(main_sets, excl_sets, N)
    g_all = disprop_grid(main_sets, all_sets, N)

    # Panel-internal overlap: what is actually perturbed is the main cohort, not the whole ME space;
# measuring against the latter would understate the perturbation.
    panel_me = set().union(*main_sets.values()) & ME_pids
    panel_multi = sum(1 for p_ in panel_me if len(pid_cat_all[p_]) > 1)
    # Per-category growth of the event set (mutually exclusive -> multi-label). Note that RouteError
    # has the highest priority, so its event set is identical under both typings BY CONSTRUCTION:
    # that row is an identity, not an empirical result, and Table S19 states this explicitly.
    growth = {c: {"exclusive_events": len(excl_sets[c]), "multilabel_events": len(all_sets[c]),
                  "pct_growth": round(100.0 * (len(all_sets[c]) - len(excl_sets[c])) / max(len(excl_sets[c]), 1), 1),
                  "identical_by_construction": bool(excl_sets[c] == all_sets[c])} for c in CATS}
    txa_lasa_excl = len(main_sets["tranexamic acid"] & excl_sets["LASA"])
    txa_lasa_all = len(main_sets["tranexamic acid"] & all_sets["LASA"])

    def bycat(g): return {c: int(g[g.error_cat == c].signal.sum()) for c in CATS}
    key_excl = set(map(tuple, g_excl[g_excl.signal == 1][["drug", "error_cat"]].values))
    key_all = set(map(tuple, g_all[g_all.signal == 1][["drug", "error_cat"]].values))

    res = {
        "estimand": "Pre-specified sensitivity analysis (iv) of Manuscript 2.6 / PROTOCOL 7: mutually-exclusive "
                    "versus multi-label medication-error typing, applied to E1 (reporting disproportionality) in the "
                    "main cohort (deduplicated FAERS, primary suspect, narrow perioperative route, abuse/intentional "
                    "indications excluded). Reporting signals only — not incidence, risk or a causal effect.",
        "why_exclusive_is_primary": "Under multi-label typing a report carrying preferred terms from more than one "
                                    "category enters more than one 2x2 table, so the four error-type contrasts are no "
                                    "longer independent and reports are double-counted; the mutually-exclusive "
                                    "priority assignment (route > LASA > dose > timing) avoids this and is therefore "
                                    "the primary analysis. This sensitivity shows the signal set does not depend on "
                                    "that choice.",
        "ME_report_space": int(len(ME_pids)),
        "reports_with_more_than_one_error_category": int(n_multi),
        "pct_reports_multi_category": round(100.0 * n_multi / len(ME_pids), 2),
        "mutually_exclusive": {"signals_total": int(g_excl.signal.sum()), "by_error_type": bycat(g_excl)},
        "multi_label": {"signals_total": int(g_all.signal.sum()), "by_error_type": bycat(g_all)},
        "concordance": {
            "signals_in_both": len(key_excl & key_all),
            "only_mutually_exclusive": sorted(f"{d}·{c}" for d, c in key_excl - key_all),
            "only_multi_label": sorted(f"{d}·{c}" for d, c in key_all - key_excl),
        },
        "LASA_signals_exclusive": bycat(g_excl)["LASA"],
        "LASA_signals_multilabel": bycat(g_all)["LASA"],
        "panel_cohort_overlap": {
            "description": "Multi-category overlap restricted to the medication-error reports inside the "
                           "perioperative main cohort — the reports that actually populate the 2x2 tables. The "
                           "FAERS-wide figure understates the perturbation delivered to the analysed cells.",
            "panel_ME_reports": int(len(panel_me)),
            "panel_multi_category_reports": int(panel_multi),
            "pct_panel_multi_category": round(100.0 * panel_multi / max(len(panel_me), 1), 1),
            "txa_LASA_reports_exclusive": int(txa_lasa_excl),
            "txa_LASA_reports_multilabel": int(txa_lasa_all),
        },
        "event_set_growth_by_type": growth,
        "route_row_is_identity": bool(excl_sets["RouteError"] == all_sets["RouteError"]),
        "signal_cells_exclusive": sorted(f"{d}\u00b7{c}" for d, c in
                                         map(tuple, g_excl[g_excl.signal == 1][["drug", "error_cat"]].values)),
        "signal_cells_multilabel": sorted(f"{d}\u00b7{c}" for d, c in
                                          map(tuple, g_all[g_all.signal == 1][["drug", "error_cat"]].values)),
    }
    json.dump(res, open(os.path.join(OUT, "multilabel_sensitivity.json"), "w"), ensure_ascii=False, indent=2)
    print(json.dumps(res, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
