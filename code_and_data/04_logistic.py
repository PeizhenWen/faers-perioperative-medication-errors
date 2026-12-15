#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 4: multivariable logistic regression for the fatal signals, adjusted for age, sex and year.
Within the medication-error report space, each significant drug x error-type combination is fitted as
   death ~ combination + age (per decade) + sex + year (centred)
giving an adjusted OR with 95% CI alongside the crude ROR_death.
Definitions are reused from 02b via importlib. Output: logistic_death_stage2.csv"""
import os, sys, importlib.util, warnings
import numpy as np, pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
# Only routine pandas/numpy warnings are silenced. statsmodels ConvergenceWarning must stay audible,
# and the convergence guards below assert on it explicitly.
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = HERE   # outputs sit beside the code
spec = importlib.util.spec_from_file_location("mod02b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)
DRUG_PANEL=b.DRUG_PANEL; CATS=b.CATS

AGE_FACT={"YR":1,"":1,"NAN":1,"MON":1/12,"WK":1/52,"DY":1/365,"DEC":10,"HR":1/8760}

def main():
    demo,drug,reac,outc,deleted=b.load_parts()
    keep=b.dedup(demo,deleted); keep_pids=set(keep["primaryid"]); N=len(keep_pids)
    for df in (drug,reac,outc): df["primaryid"]=b.to_int(df["primaryid"])
    drug=drug[drug["primaryid"].isin(keep_pids)]; reac=reac[reac["primaryid"].isin(keep_pids)]; outc=outc[outc["primaryid"].isin(keep_pids)]
    death=set(outc[outc["outc_cod"]=="DE"]["primaryid"]) & keep_pids

    # mutually-exclusive error categories
    reac["cat"]=reac["pt"].str.upper().map(b.CLEAN_PT2CAT); reac_c=reac.dropna(subset=["cat"])
    pid_cat_all=reac_c.groupby("primaryid")["cat"].apply(set).to_dict()
    pid_cat_excl={p:sorted(cs,key=lambda c:b.CAT_PRIORITY[c])[0] for p,cs in pid_cat_all.items()}
    excl_sets={c:set(p for p,cc in pid_cat_excl.items() if cc==c) for c in CATS}
    ME_pids=set(pid_cat_all.keys())

    # narrow-perioperative primary-suspect drug sets, identical to the main analysis
    drug_ps=drug[drug["role_cod"]=="PS"]
    pid_ps={d:set(drug_ps[drug_ps["drug"]==d]["primaryid"]) & keep_pids for d in DRUG_PANEL}
    periop=set()
    for pid,g in drug_ps.groupby("primaryid"):
        if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist()): periop.add(pid)
    periop &= keep_pids
    periop -= b.load_abuse_pids(keep_pids)   # indication filter, identical to the main analysis
    MAIN={d:pid_ps[d]&periop for d in DRUG_PANEL}

    # covariate frame over the ME report space
    kd=keep[keep["primaryid"].isin(ME_pids)].copy()
    a=pd.to_numeric(kd["age"],errors="coerce")
    fac=kd["age_cod"].fillna("YR").str.upper().map(AGE_FACT).fillna(1)
    ay=(a*fac).clip(0,120)
    kd["age_dec"]=((ay-ay.median())/10).fillna(0.0)          # per decade; missing -> median (0)
    kd["age_miss"]=ay.isna().astype(int)
    kd["sexc"]=kd["sex"].map(lambda x:"F" if x=="F" else ("M" if x=="M" else "U"))
    yr=pd.to_numeric(kd["fda_dt"].str[:4],errors="coerce")
    kd["year_c"]=(yr-2018).fillna(0.0)
    kd["death"]=kd["primaryid"].isin(death).astype(int)
    base=kd.set_index("primaryid")[["death","age_dec","age_miss","sexc","year_c"]]
    print(f"ME report space N={len(base)} | deaths {int(base.death.sum())}")

    # combinations fitted: those BH-significant in death_signals (plus an n_death>=5 fallback)
    ds=pd.read_csv(os.path.join(OUT,"death_signals_stage2.csv"))
    targets=ds[(ds.signal_death==1) | (ds.n_death>=5)][["drug","error_cat","n_reports","n_death","reporting_case_fatality","ROR_death","ROR_death_lo","ROR_death_hi"]].drop_duplicates()

    rows=[]
    for r in targets.itertuples(index=False):
        combo=MAIN[r.drug] & excl_sets[r.error_cat]
        base["combo"]=pd.Series(base.index.isin(combo), index=base.index).astype(int)
        try:
            # Convergence guards. statsmodels' Logit.fit() does NOT raise on non-convergence: it
            # emits a ConvergenceWarning (which filterwarnings can swallow) and returns a result
            # object regardless. mle_retvals['converged'] is therefore checked explicitly and the
            # log-likelihood is cross-validated against an independent algorithm (IRLS-GLM), so a fit
            # that stops silently at a sub-optimal point cannot write a wrong adjusted OR into a
            # frozen artifact. Either guard failing is a hard error, never a silent downgrade.
            FORM="death ~ combo + age_dec + age_miss + C(sexc) + year_c"
            m=smf.logit(FORM, data=base).fit(disp=0)
            assert m.mle_retvals.get("converged"), f"logit not converged for {r.drug}·{r.error_cat}"
            g=smf.glm(FORM, data=base, family=sm.families.Binomial()).fit()
            assert abs(float(m.llf)-float(g.llf))<1e-6, \
                f"Newton and IRLS disagree on the log-likelihood for {r.drug}·{r.error_cat} ({m.llf} vs {g.llf})"
            aOR=float(np.exp(m.params["combo"])); ci=np.exp(m.conf_int().loc["combo"]).tolist(); p=float(m.pvalues["combo"])
        except Exception as e:
            print(f"[FATAL] logit guard failed for {r.drug}·{r.error_cat}: {e}")
            raise
        rows.append(dict(drug=r.drug,error_cat=r.error_cat,n_reports=int(r.n_reports),n_death=int(r.n_death),
            reporting_case_fatality=r.reporting_case_fatality,
            crude_ROR_death=r.ROR_death,crude_lo=r.ROR_death_lo,crude_hi=r.ROR_death_hi,
            adj_OR=round(aOR,2) if aOR is not None else None, adj_lo=round(ci[0],2) if ci[0] is not None else None,
            adj_hi=round(ci[1],2) if ci[1] is not None else None, adj_p=p))
    res=pd.DataFrame(rows).sort_values("crude_ROR_death",ascending=False)
    res.to_csv(os.path.join(OUT,"logistic_death_stage2.csv"),index=False)
    print("\n=== adjusted OR vs crude ROR_death (top 12) ===")
    print(res[["drug","error_cat","n_death","reporting_case_fatality","crude_ROR_death","adj_OR","adj_lo","adj_hi"]].head(12).to_string(index=False))
    print("\nsaved logistic_death_stage2.csv")

if __name__=="__main__":
    main()
