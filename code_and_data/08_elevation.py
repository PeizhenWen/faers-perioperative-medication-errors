#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""08_elevation.py — external corroboration, temporal persistence and interception analyses.
Reuses 02b_analyze's load/dedup/error-typing/perioperative cohort verbatim so numbers match the main analysis.
Outputs frozen CSV/JSON consumed by the manuscript + run_all_checks.
  Temporal (NRFit): annual counts + reporting case-fatality of wrong-route/LASA tranexamic acid and
     the neuraxial subset, across the ISO 80369-6 (NRFit) rollout window.
  Interception: fraction of dangerous panel errors coded 'Intercepted medication error'
     vs reaching the patient with a serious/fatal outcome — operationalises the human-factors hierarchy.
  Literature triangulation (FAERS side): the FAERS neuraxial tranexamic-acid count + deaths, for triangulation vs the published
     case literature (Patel 2023, Eur J Anaesthesiol: 22 cases, 36% death).
All quantities are reporting signals, not incidence.
"""
import os, sys, json, glob, importlib.util
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("b2", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)   # top level only defines; main() guarded

NEURAXIAL_ROUTE_TOK = ["INTRATHECAL","INTRASPINAL","EPIDURAL","SPINAL"]
NEURAXIAL_INDI_TOK  = ["SPINAL","INTRATHECAL","EPIDURAL","NEURAXIAL","CAESAREAN","CESAREAN","LABOUR","LABOR","OBSTETRIC"]

def main():
    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted)
    keep_pids = set(keep["primaryid"]); N = len(keep_pids)
    year = keep.assign(year=keep["fda_dt"].str[:4]).set_index("primaryid")["year"].to_dict()
    for df in (drug, reac, outc): df["primaryid"] = b.to_int(df["primaryid"])
    drug = drug[drug["primaryid"].isin(keep_pids)]; reac = reac[reac["primaryid"].isin(keep_pids)]; outc = outc[outc["primaryid"].isin(keep_pids)]
    death_pids = set(outc[outc["outc_cod"]=="DE"]["primaryid"]) & keep_pids
    serious_codes = {"DE","LT","HO","DS","CA","RI"}
    serious_pids = set(outc[outc["outc_cod"].isin(serious_codes)]["primaryid"]) & keep_pids

    # error typing (mutually-exclusive, identical to 02b)
    reac["cat"] = reac["pt"].str.upper().map(b.CLEAN_PT2CAT)
    reac_c = reac.dropna(subset=["cat"])
    pid_cat_all = reac_c.groupby("primaryid")["cat"].apply(set).to_dict()
    def excl_cat(cs): return sorted(cs, key=lambda c: b.CAT_PRIORITY[c])[0] if cs else None
    pid_cat_excl = {p: excl_cat(cs) for p, cs in pid_cat_all.items()}
    ME_pids = set(pid_cat_all.keys())
    excl_sets = {c: set(p for p,cc in pid_cat_excl.items() if cc==c) for c in b.CATS}

    # panel cohort (identical to 02b): PS × perioperative-narrow × exclude abuse
    drug_ps = drug[drug["role_cod"]=="PS"]
    pid_drug_ps = {d: set(drug_ps[drug_ps["drug"]==d]["primaryid"]) & keep_pids for d in b.DRUG_PANEL}
    periop = {}
    for pid,g in drug_ps.groupby("primaryid"):
        periop[pid] = b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist())
    periop_pids = {p for p,v in periop.items() if v}
    abuse_pids = b.load_abuse_pids(keep_pids)
    pid_drug_ps = {d: pid_drug_ps[d]-abuse_pids for d in b.DRUG_PANEL}
    periop_pids = periop_pids - abuse_pids
    MAIN = {d: pid_drug_ps[d] & periop_pids for d in b.DRUG_PANEL}

    def combo(drug_name, cat): return MAIN[drug_name] & excl_sets[cat]

    # ---- INDI for neuraxial subset ----
    indi_fs = sorted(glob.glob(os.path.join(b.PARTS, "*_indi.csv.gz")))
    indi = pd.concat([pd.read_csv(f, dtype=str) for f in indi_fs], ignore_index=True)
    indi["primaryid"] = b.to_int(indi["primaryid"])
    indi = indi[indi["primaryid"].isin(keep_pids)]
    pid_indi = indi.groupby("primaryid")["indi_pt"].apply(lambda s: " ".join(x for x in s.fillna("").str.upper())).to_dict()
    # route per PS drug row (for neuraxial-by-route)
    pid_route = drug_ps.groupby("primaryid")["route"].apply(lambda s: " ".join(x for x in s.fillna("").str.upper())).to_dict()

    def is_neuraxial(pid):
        rt = pid_route.get(pid,""); ind = pid_indi.get(pid,"")
        return any(t in rt for t in NEURAXIAL_ROUTE_TOK) or any(t in ind for t in NEURAXIAL_INDI_TOK)

    out = {}

    # ================= LEVER 3: temporal / NRFit =================
    def annual(pidset):
        yr = pd.Series([year.get(p) for p in pidset])
        yr = yr[yr.notna() & yr.str.isdigit()].astype(int)
        return yr.value_counts().sort_index()
    def annual_deaths(pidset):
        return annual(pidset & death_pids)

    temporal_rows = []
    targets = {"TXA·route": combo("tranexamic acid","RouteError"),
               "TXA·LASA": combo("tranexamic acid","LASA"),
               "TXA·route·neuraxial": {p for p in combo("tranexamic acid","RouteError") if is_neuraxial(p)},
               "NMBA·LASA": set().union(*[combo(d,"LASA") for d in ["rocuronium","vecuronium","cisatracurium","succinylcholine","atracurium"]])}
    for label, ps in targets.items():
        a = annual(ps); ad = annual_deaths(ps)
        for y in range(2012, 2027):
            if a.get(y,0) or ad.get(y,0):
                temporal_rows.append(dict(signal=label, year=y, n_reports=int(a.get(y,0)), n_death=int(ad.get(y,0))))
    temporal = pd.DataFrame(temporal_rows)
    temporal.to_csv(os.path.join(HERE,"temporal_nrfit.csv"), index=False)

    # period split around ISO 80369-6 (published 2016; broad NRFit implementation from ~2019/2021)
    def period_counts(ps, y0, y1):
        s = {p for p in ps if str(year.get(p,"")).isdigit() and y0 <= int(year.get(p)) <= y1}
        return len(s), len(s & death_pids)
    periods = [("2013-2015 pre-ISO80369-6",2013,2015),("2016-2020 rollout",2016,2020),("2021-2025 post",2021,2025)]
    txa_route = combo("tranexamic acid","RouteError")
    out["lever3_txa_route_by_period"] = [dict(period=lbl, n=period_counts(txa_route,a,z)[0], deaths=period_counts(txa_route,a,z)[1]) for lbl,a,z in periods]
    out["lever3_txa_route_total"] = dict(n=len(txa_route), deaths=len(txa_route & death_pids))
    out["lever3_txa_route_neuraxial"] = dict(n=len(targets["TXA·route·neuraxial"]), deaths=len(targets["TXA·route·neuraxial"] & death_pids))

    # ================= LEVER 4: interception / reachability =================
    intercept_pids = set(reac[reac["pt"].str.upper()=="INTERCEPTED MEDICATION ERROR"]["primaryid"]) & keep_pids
    inter_rows = []
    for cat in b.CATS:
        panel_cat = set().union(*[combo(d,cat) for d in b.DRUG_PANEL])
        nrep = len(panel_cat); ninter = len(panel_cat & intercept_pids)
        nreached_serious = len((panel_cat - intercept_pids) & serious_pids)
        ndeath = len(panel_cat & death_pids)
        inter_rows.append(dict(error_cat=cat, n_reports=nrep, n_intercepted=ninter,
            pct_intercepted=round(100*ninter/nrep,1) if nrep else None,
            n_reached_serious=nreached_serious, n_death=ndeath,
            pct_death=round(100*ndeath/nrep,1) if nrep else None))
    inter = pd.DataFrame(inter_rows)
    inter.to_csv(os.path.join(HERE,"interception.csv"), index=False)
    # headline: dangerous errors (route+LASA) — intercepted vs reached patient
    danger = set().union(*[combo(d,"RouteError") for d in b.DRUG_PANEL]) | set().union(*[combo(d,"LASA") for d in b.DRUG_PANEL])
    out["lever4"] = dict(danger_n=len(danger), danger_intercepted=len(danger & intercept_pids),
        danger_pct_intercepted=round(100*len(danger & intercept_pids)/len(danger),1),
        danger_death=len(danger & death_pids), danger_pct_death=round(100*len(danger & death_pids)/len(danger),1),
        panel_intercept_total=len(set().union(*[combo(d,c) for d in b.DRUG_PANEL for c in b.CATS]) & intercept_pids))

    # ================= LEVER 1 (FAERS side): neuraxial TXA for triangulation =================
    txa_route_neur = targets["TXA·route·neuraxial"]; txa_lasa = combo("tranexamic acid","LASA")
    txa_lasa_neur = {p for p in txa_lasa if is_neuraxial(p)}
    txa_all_error = txa_route | txa_lasa
    # explicitly intrathecal by ROUTE field (not inferred from indication)
    txa_route_intrathecal = {p for p in txa_route if "INTRATHECAL" in pid_route.get(p,"")}
    out["lever1_faers_triangulation"] = dict(
        txa_route_intrathecal_explicit=len(txa_route_intrathecal),
        txa_route_n=len(txa_route), txa_route_death=len(txa_route & death_pids),
        txa_lasa_n=len(txa_lasa), txa_lasa_death=len(txa_lasa & death_pids),
        txa_route_neuraxial_n=len(txa_route_neur), txa_route_neuraxial_death=len(txa_route_neur & death_pids),
        txa_any_error_n=len(txa_all_error), txa_any_error_death=len(txa_all_error & death_pids),
        txa_neuraxial_any_n=len(txa_route_neur | txa_lasa_neur), txa_neuraxial_any_death=len((txa_route_neur|txa_lasa_neur) & death_pids))
    # NMBA·LASA arm (triangulated vs Alj 2024, Morocco: rocuronium look-alike, 6 cases, 1 death)
    nmba = ["rocuronium","vecuronium","cisatracurium","succinylcholine","atracurium"]
    nmba_lasa = set().union(*[combo(d,"LASA") for d in nmba])
    roc_lasa = combo("rocuronium","LASA")
    out["lever1_nmba_triangulation"] = dict(
        nmba_lasa_n=len(nmba_lasa), nmba_lasa_death=len(nmba_lasa & death_pids),
        rocuronium_lasa_n=len(roc_lasa), rocuronium_lasa_death=len(roc_lasa & death_pids))

    json.dump(out, open(os.path.join(HERE,"elevation_summary.json"),"w"), ensure_ascii=False, indent=2)

    print("=== SANITY (must match frozen): TXA·route n=%d d=%d ; TXA·LASA n=%d d=%d ==="%(
        len(txa_route), len(txa_route&death_pids), len(txa_lasa), len(txa_lasa&death_pids)))
    print("\n--- Temporal (TXA·route by period) ---"); print(json.dumps(out["lever3_txa_route_by_period"], ensure_ascii=False, indent=1))
    print("neuraxial TXA·route:", out["lever3_txa_route_neuraxial"])
    print("\n--- Interception ---"); print(inter.to_string(index=False)); print("danger:", out["lever4"])
    print("\n--- FAERS literature triangulation ---"); print(json.dumps(out["lever1_faers_triangulation"], ensure_ascii=False, indent=1))
    print("\nAnnual temporal head:\n", temporal.to_string(index=False))

if __name__ == "__main__":
    main()
