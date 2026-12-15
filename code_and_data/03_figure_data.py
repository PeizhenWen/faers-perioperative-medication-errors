#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 3: figure-supporting data. Reuses the definitions in 02b and computes the quantities the
figures need that 02b does not itself emit:
  (1) reporting disproportionality under three conditions (main = narrow route, primary suspect;
      sensitivity = broad route; sensitivity = narrow route, primary+secondary suspect), for the
      algorithm-concordance and sensitivity panels;
  (2) the case-selection cascade counts behind Figure 1.
02b is loaded via importlib rather than re-implemented, so every definition is identical.
Outputs: signals_multicondition.csv, flow_counts.json"""
import os, sys, json, importlib.util
import numpy as np, pandas as pd
from scipy.stats import gamma as gammadist

HERE = os.path.dirname(os.path.abspath(__file__))
OUT  = HERE   # outputs sit beside the code and frozen data
# 02b is loaded via importlib because its module name starts with a digit; __name__ is not
# __main__ there, so its main() does not run on import.
spec = importlib.util.spec_from_file_location("mod02b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)

DRUG_PANEL = b.DRUG_PANEL; CATS = b.CATS

def ebgm(obs, E):
    obs=np.asarray(obs,float); E=np.asarray(E,float).clip(1e-6)
    rr=obs.clip(0.5)/E; al=rr.mean()**2/rr.var() if rr.var()>0 else 1.0; be=rr.mean()/rr.var() if rr.var()>0 else 1.0
    return np.round((al+obs)/(be+E),2), np.round(gammadist.ppf(0.05,al+obs,scale=1/(be+E)),2)

def disprop_grid(drug_sets, cat_sets, N):
    rows=[]
    for d in DRUG_PANEL:
        D=drug_sets[d]; dt=len(D)
        for c in CATS:
            E=cat_sets[c]; a=len(D & E); bb=dt-a; cc=len(E)-a; dd=N-a-bb-cc
            s=b.stats2x2(a,bb,cc,dd)
            rows.append(dict(drug=d,drug_class=DRUG_PANEL[d],error_cat=c,a=a,drug_total=dt,event_total=len(E),
                ROR=round(s["ROR"],3),ROR_lo=round(s["ROR_lo"],3),PRR=round(s["PRR"],3),
                IC025=round(s["IC025"],3),E_exp=round(s["E"],4),chi2_p=b.chi2_p(s["chi2"])))
    df=pd.DataFrame(rows); df["p_BH"]=b.bh(df["chi2_p"].values)
    df["EBGM_gps"],df["EB05_gps"]=ebgm(df["a"].values,df["E_exp"].values)
    df["signal"]=((df.ROR_lo>1)&(df.a>=3)&(df.IC025>0)&(df.p_BH<0.05)).astype(int)
    return df

def main():
    demo,drug,reac,outc,deleted=b.load_parts()
    keep=b.dedup(demo,deleted); keep_pids=set(keep["primaryid"]); N=len(keep_pids)
    total_demo=len(demo)
    for df in (drug,reac,outc): df["primaryid"]=b.to_int(df["primaryid"])
    drug=drug[drug["primaryid"].isin(keep_pids)]; reac=reac[reac["primaryid"].isin(keep_pids)]; outc=outc[outc["primaryid"].isin(keep_pids)]
    death_pids=set(outc[outc["outc_cod"]=="DE"]["primaryid"]) & keep_pids

    # mutually-exclusive error categories
    reac["cat"]=reac["pt"].str.upper().map(b.CLEAN_PT2CAT); reac_c=reac.dropna(subset=["cat"])
    pid_cat_all=reac_c.groupby("primaryid")["cat"].apply(set).to_dict()
    pid_cat_excl={p:sorted(cs,key=lambda c:b.CAT_PRIORITY[c])[0] for p,cs in pid_cat_all.items()}
    excl_sets={c:set(p for p,cc in pid_cat_excl.items() if cc==c) for c in CATS}
    ME_pids=set(pid_cat_all.keys())

    # drug sets and the perioperative definition
    drug_ps=drug[drug["role_cod"]=="PS"]; drug_psss=drug
    pid_ps={d:set(drug_ps[drug_ps["drug"]==d]["primaryid"]) & keep_pids for d in DRUG_PANEL}
    pid_psss={d:set(drug_psss[drug_psss["drug"]==d]["primaryid"]) & keep_pids for d in DRUG_PANEL}
    def periop_set(dsub):
        s=set()
        for pid,g in dsub.groupby("primaryid"):
            if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist()): s.add(pid)
        return s & keep_pids
    periop_ps=periop_set(drug_ps); periop_psss=periop_set(drug_psss)

    # indication filter, identical to the 02b main analysis
    abuse=b.load_abuse_pids(keep_pids)
    pid_ps={d:pid_ps[d]-abuse for d in DRUG_PANEL}
    pid_psss={d:pid_psss[d]-abuse for d in DRUG_PANEL}
    periop_ps=periop_ps-abuse; periop_psss=periop_psss-abuse

    # the three conditions
    conds={
      "main_narrowPS":     {d:pid_ps[d]   & periop_ps   for d in DRUG_PANEL},
      "sensRoute_broadPS": {d:pid_ps[d]                 for d in DRUG_PANEL},   # route unrestricted
      "sensRole_narrowPSSS":{d:pid_psss[d] & periop_psss for d in DRUG_PANEL},
    }
    frames=[]
    for tag,sets in conds.items():
        g=disprop_grid(sets, excl_sets, N); g.insert(0,"condition",tag); frames.append(g)
    allg=pd.concat(frames, ignore_index=True)
    allg.to_csv(os.path.join(OUT,"signals_multicondition.csv"), index=False)

    # case-selection cascade (Figure 1)
    panel_ps_any=len(set().union(*pid_ps.values()))
    panel_ps_periop=len(set().union(*conds["main_narrowPS"].values()))
    panel_ps_periop_err=len(set().union(*conds["main_narrowPS"].values()) & ME_pids)
    flow={
      "raw_demo_rows": int(total_demo),
      "deduped_cases_N": int(N),
      "deleted_cases": int(len(deleted)),
      "death_reports": int(len(death_pids)),
      "ME_report_space": int(len(ME_pids)),
      "panel_PS_anyroute": int(panel_ps_any),
      "panel_PS_perioperative": int(panel_ps_periop),
      "panel_PS_periop_with_error": int(panel_ps_periop_err),
      "conditions_signals": {t:int(allg[(allg.condition==t)].signal.sum()) for t in conds},
    }
    json.dump(flow, open(os.path.join(OUT,"flow_counts.json"),"w"), ensure_ascii=False, indent=2)
    print("flow_counts:", json.dumps(flow, ensure_ascii=False))
    print("signals_multicondition rows:", len(allg), "| signals by condition:", flow["conditions_signals"])

if __name__=="__main__":
    main()
