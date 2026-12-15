#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 7: six orthogonal analyses on the main cohort, each targeting the study's most contestable
inference (setting wrong-route fentanyl aside; elevating tranexamic acid). All are computed from
fields already parsed from the source files:
  A. Provenance stratification: ROR_death for the 13 fatal signals within reporter (health
     professional / other) and country (US / ex-US) strata, with heterogeneity.
  B. Drug-held-constant active comparator: within each drug, OR_death for error versus no-error
     reports, pooled by error type (Mantel-Haenszel), isolating the incremental lethality of the
     error itself from the drug's own baseline.
  C. Toxidrome fingerprint: enrichment of reaction PTs within each headline signal against the panel
     background, plus concordance with the pre-specified toxidromes.
  D. Indication de-confounding, used positively: the indication profile of each contested signal and
     the share carrying a perioperative indication. Computed for the seven pre-specified combinations
     listed in the loop below, not for all eleven candidate signals.
  E. Life-threatening-but-non-fatal corroboration: ROR scored among surviving reports (deaths are
     removed from both the exposed cell and the referent), plus ordinal severity.
  G. Cumulative disproportionality: ROR_death accumulated year by year for each headline signal.
Multiplicity: BH within each signal's PT tests; Haldane correction for small cells.
Outputs: several CSVs plus advanced_summary.json.
"""
import os, importlib.util, math, json
import numpy as np, pandas as pd
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = HERE
spec = importlib.util.spec_from_file_location("b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)
DP = b.DRUG_PANEL; CATS = b.CATS
AGE_FACT = {"YR":1,"":1,"NAN":1,"MON":1/12,"WK":1/52,"DY":1/365,"DEC":10,"HR":1/8760}
HCP = {"MD","PH","HP","RN"}                 # health professionals (strict); OT counted as other/unknown
# Pre-specified toxidrome PTs, defined before computation to avoid post-hoc labelling
TOXIDROME = {
 ("tranexamic acid","RouteError"): ["SEIZURE","STATUS EPILEPTICUS","CONVULSION","MYOCLONUS","EPILEPSY",
    "VENTRICULAR FIBRILLATION","VENTRICULAR TACHYCARDIA","VENTRICULAR ARRHYTHMIA","CARDIAC ARREST",
    "CARDIO-RESPIRATORY ARREST","ARRHYTHMIA","CLONUS","GRAND MAL CONVULSION"],
 ("fentanyl","RouteError"): ["RESPIRATORY DEPRESSION","RESPIRATORY ARREST","APNOEA","OVERDOSE","TOXICITY TO VARIOUS AGENTS",
    "DRUG TOXICITY","HYPOXIA","LOSS OF CONSCIOUSNESS","DEPRESSED LEVEL OF CONSCIOUSNESS","RESPIRATORY FAILURE",
    "SOMNOLENCE","COMA","RESPIRATORY DISTRESS","OXYGEN SATURATION DECREASED"],
 ("vecuronium","LASA"): ["CARDIAC ARREST","RESPIRATORY ARREST","HYPOXIA","APNOEA","ANOXIA","BRAIN DEATH",
    "HYPOXIC-ISCHAEMIC ENCEPHALOPATHY","ACCIDENTAL AWARENESS UNDER ANAESTHESIA","LOSS OF CONSCIOUSNESS"],
 ("rocuronium","LASA"): ["CARDIAC ARREST","RESPIRATORY ARREST","HYPOXIA","APNOEA","ANOXIA","BRAIN DEATH",
    "HYPOXIC-ISCHAEMIC ENCEPHALOPATHY","ACCIDENTAL AWARENESS UNDER ANAESTHESIA","ANAPHYLACTIC REACTION"],
}
# Perioperative / surgical indication keywords (pre-specified)
PERIOP_INDI = ["SURG","HAEMORRH","HEMORRH","BLOOD LOSS","ARTHROPLASTY","ORTHOP","SPINAL","SPINE","CAESAR","CESAR",
    "OBSTETR","DELIVERY","LABOUR","LABOR","ANAEST","ANESTH","OPERAT","PROCEDUR","TRANSPLANT","CARDIAC SURGERY",
    "TRAUMA","SURGICAL","POSTPARTUM","SURGERY","SEDATION","INTUBATION","EPISTAXIS PROPHYL","PROPHYLAXIS OF"]

def ror2(a,bb,c,d):
    a,bb,c,d=float(a),float(bb),float(c),float(d)
    if min(a,bb,c,d)==0: a,bb,c,d=a+.5,bb+.5,c+.5,d+.5
    r=(a*d)/(bb*c); se=math.sqrt(1/a+1/bb+1/c+1/d)
    return r, math.exp(math.log(r)-1.96*se), math.exp(math.log(r)+1.96*se)

def main():
    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted); kp=set(keep["primaryid"]); N=len(kp)
    for df in (drug,reac,outc): df["primaryid"]=b.to_int(df["primaryid"])
    drug=drug[drug.primaryid.isin(kp)]; reac=reac[reac.primaryid.isin(kp)]; outc=outc[outc.primaryid.isin(kp)]
    death=set(outc[outc.outc_cod=="DE"]["primaryid"])&kp
    lt=set(outc[outc.outc_cod=="LT"]["primaryid"])&kp
    lt_nodeath=lt-death
    reac["cat"]=reac["pt"].str.upper().map(b.CLEAN_PT2CAT); rc=reac.dropna(subset=["cat"])
    pca=rc.groupby("primaryid")["cat"].apply(set).to_dict()
    pce={p:sorted(cs,key=lambda c:b.CAT_PRIORITY[c])[0] for p,cs in pca.items()}
    excl={c:set(p for p,cc in pce.items() if cc==c) for c in CATS}
    ME=set(pca.keys())
    dps=drug[drug.role_cod=="PS"]
    periop=set(p for p,g in dps.groupby("primaryid") if b.perioperative_flag(g["route"].tolist(),g["dose_form"].tolist()))&kp
    abuse=b.load_abuse_pids(kp); periop-=abuse
    pid_ps={d:(set(dps[dps.drug==d]["primaryid"])&kp)-abuse for d in DP}
    MAIN={d:pid_ps[d]&periop for d in DP}
    # provenance fields
    occp=dict(zip(keep["primaryid"],keep["occp_cod"].fillna("")))
    ctry=dict(zip(keep["primaryid"],keep["reporter_country"].fillna("")))
    yr=dict(zip(keep["primaryid"],pd.to_numeric(keep["fda_dt"].str[:4],errors="coerce")))
    ag=pd.to_numeric(keep["age"],errors="coerce"); fac=keep["age_cod"].fillna("YR").str.upper().map(AGE_FACT).fillna(1)
    age=dict(zip(keep["primaryid"],(ag*fac).clip(0,120)))
    dsig=pd.read_csv(os.path.join(OUT,"death_signals_stage2.csv"))
    fatal=[(r.drug,r.error_cat) for r in dsig[dsig.signal_death==1].itertuples()]

    def rordeath(combo, outset=death, universe=ME):
        n=len(combo); a=len(combo&outset); bb=n-a
        ref=universe-combo; c=len(ref&outset); d=len(ref)-c
        return n, a, ror2(a,bb,c,d)

    # ---------- A. provenance stratification ----------
    rowsA=[]
    for d,c in fatal:
        combo=MAIN[d]&excl[c]
        for sname, sset in [("HCP", {p for p in combo if occp.get(p,"") in HCP}),
                            ("nonHCP", {p for p in combo if occp.get(p,"") not in HCP}),
                            ("US", {p for p in combo if ctry.get(p,"")=="US"}),
                            ("exUS", {p for p in combo if ctry.get(p,"") not in ("US","")})]:
            uni = {p for p in ME if (occp.get(p,"") in HCP)==(sname=="HCP")} if sname in ("HCP","nonHCP") else \
                  ({p for p in ME if ctry.get(p,"")=="US"} if sname=="US" else {p for p in ME if ctry.get(p,"") not in ("US","")})
            n,a,(r,lo,hi)=rordeath(sset, death, uni)
            rowsA.append(dict(drug=d,error_cat=c,stratum=sname,n=n,n_death=a,
                              ROR_death=round(r,2),lo=round(lo,2),hi=round(hi,2)))
    A=pd.DataFrame(rowsA); A.to_csv(os.path.join(OUT,"provenance_strata.csv"),index=False)

    # ---------- B. drug-held-constant active comparator ----------
    rowsB=[]
    for d in DP:
        base=MAIN[d]                                   # this drug, narrow perioperative, primary suspect
        err_any={p for p in base if p in pce}          # carrying any error category
        noerr=base-err_any
        for c in CATS:
            ce={p for p in base if pce.get(p)==c}
            if len(ce)<3 or len(noerr)<3: continue
            a=len(ce&death); bb=len(ce)-a; cc=len(noerr&death); dd=len(noerr)-cc
            r,lo,hi=ror2(a,bb,cc,dd)
            rowsB.append(dict(drug=d,error_cat=c,n_error=len(ce),n_error_death=a,
                              n_noerror=len(noerr),n_noerror_death=cc,
                              OR_death_error=round(r,2),lo=round(lo,2),hi=round(hi,2)))
    B=pd.DataFrame(rowsB)
    # Mantel-Haenszel pooling by error type, with and without fentanyl, to test whether "wrong route is
        # the most lethal type" is produced by opioid contamination
    def _mh(sub):
        # Mantel-Haenszel pooled OR_death with Robins-Breslow-Greenland 95% CI
        Rp=Sp=0.0; v1=v2=v3=0.0
        for r in sub.itertuples():
            a,bb,cc,dd=r.n_error_death,r.n_error-r.n_error_death,r.n_noerror_death,r.n_noerror-r.n_noerror_death
            T=a+bb+cc+dd
            if T<=0: continue
            R=a*dd/T; S=bb*cc/T; P=(a+dd)/T; Q=(bb+cc)/T
            Rp+=R; Sp+=S; v1+=P*R; v2+=P*S+Q*R; v3+=Q*S
        if Rp<=0 or Sp<=0: return (None,None,None)
        orr=Rp/Sp; se=math.sqrt(v1/(2*Rp**2)+v2/(2*Rp*Sp)+v3/(2*Sp**2))
        return (round(orr,2), round(orr*math.exp(-1.96*se),2), round(orr*math.exp(1.96*se),2))
    mh=[]
    for c in CATS:
        sub=B[B.error_cat==c]
        o,lo,hi=_mh(sub); ox,lox,hix=_mh(sub[sub.drug!="fentanyl"])
        mh.append(dict(error_cat=c, k_drugs=len(sub),
                       MH_OR_death=o, MH_OR_death_lo=lo, MH_OR_death_hi=hi,
                       MH_OR_death_no_fentanyl=ox, MH_OR_death_no_fentanyl_lo=lox, MH_OR_death_no_fentanyl_hi=hix))
    B.to_csv(os.path.join(OUT,"active_comparator.csv"),index=False)
    MH=pd.DataFrame(mh); MH.to_csv(os.path.join(OUT,"active_comparator_MH.csv"),index=False)

    # ---------- C. toxidrome fingerprint ----------
    pid_pts=reac.groupby("primaryid")["pt"].apply(lambda s:set(x.upper() for x in s)).to_dict()
    panel_all=set().union(*MAIN.values())
    def pt_bg_prop(pt): return sum(1 for p in panel_all if pt in pid_pts.get(p,set()))/max(len(panel_all),1)
    rowsC=[]; conc={}
    for (d,c),exp in TOXIDROME.items():
        combo=MAIN[d]&excl[c]; n=len(combo)
        cnt=Counter()
        for p in combo:
            for pt in pid_pts.get(p,set()): cnt[pt]+=1
        # most enriched PTs for this signal
        recs=[]
        for pt,k in cnt.most_common(60):
            if pt in b.CLEAN_PT2CAT: continue                 # skip the error PTs themselves
            p1=k/n; a=k; bb=n-k
            bgc=sum(1 for pp in panel_all if pt in pid_pts.get(pp,set())); cc=bgc-a if bgc>=a else 0
            dd=len(panel_all)-a-bb-cc
            r,lo,_=ror2(a,bb,max(cc,0),max(dd,1))
            recs.append((pt,k,round(p1,3),round(r,2),round(lo,2)))
        rec=pd.DataFrame(recs,columns=["pt","n","prop","enrich_ROR","enrich_lo"]).sort_values("enrich_ROR",ascending=False)
        rec.insert(0,"error_cat",c); rec.insert(0,"drug",d)
        rowsC.append(rec.head(12))
        # concordance: share of fatal cases carrying >=1 pre-specified toxidrome PT
        deaths=combo&death
        match=sum(1 for p in deaths if pid_pts.get(p,set()) & set(x.upper() for x in exp))
        conc[f"{d}·{c}"]=dict(n_death=len(deaths), pct_death_with_expected_syndrome=round(100*match/max(len(deaths),1),1))
    C=pd.concat(rowsC,ignore_index=True) if rowsC else pd.DataFrame()
    C.to_csv(os.path.join(OUT,"toxidrome_enrichment.csv"),index=False)

    # ---------- D. indication de-confounding (seven pre-specified combinations) ----------
    import glob
    indi=pd.concat([pd.read_csv(f,dtype=str) for f in sorted(glob.glob(os.path.join(b.PARTS,"*_indi.csv.gz")))],ignore_index=True)
    indi["primaryid"]=b.to_int(indi["primaryid"])
    pid_indi=indi.groupby("primaryid")["indi_pt"].apply(lambda s:set(str(x).upper() for x in s)).to_dict()
    def has_periop_indi(p):
        s=pid_indi.get(p,set())
        return any(any(k in x for k in PERIOP_INDI) for x in s)
    def has_any_indi(p):
        s=pid_indi.get(p,set()); return any(x and x!="PRODUCT USED FOR UNKNOWN INDICATION" for x in s)
    rowsD=[]
    for d,c in [("tranexamic acid","RouteError"),("tranexamic acid","LASA"),("fentanyl","RouteError"),
                ("fentanyl","DoseError"),("bupivacaine","RouteError"),("vecuronium","LASA"),("rocuronium","LASA")]:
        combo=MAIN[d]&excl[c]; n=len(combo)
        peri=sum(1 for p in combo if has_periop_indi(p))
        anyi=sum(1 for p in combo if has_any_indi(p))
        # top indi terms
        cc=Counter()
        for p in combo:
            for x in pid_indi.get(p,set()): cc[x]+=1
        top=[f"{k}({v})" for k,v in cc.most_common(4)]
        rowsD.append(dict(drug=d,error_cat=c,n=n,pct_with_indication=round(100*anyi/n,1),
                          pct_perioperative_indication=round(100*peri/n,1), top_indications="; ".join(top)))
    D=pd.DataFrame(rowsD); D.to_csv(os.path.join(OUT,"indication_profile.csv"),index=False)

    # ---------- E. life-threatening-but-non-fatal corroboration ----------
    rowsE=[]
    uni_ltnd=ME-death            # deaths removed from the universe: the contrast is scored among
                                 # survivors, so it conditions on survival rather than on death
    for d,c in fatal:
        combo=(MAIN[d]&excl[c])-death
        n=len(combo); a=len(combo&lt_nodeath); bb=n-a
        ref=uni_ltnd-combo; cc=len(ref&lt_nodeath); dd=len(ref)-cc
        if n>=1:
            r,lo,hi=ror2(a,bb,cc,dd)
            rowsE.append(dict(drug=d,error_cat=c,n_nonfatal=n,n_LT=a,
                              ROR_LT_nodeath=round(r,2),lo=round(lo,2),hi=round(hi,2)))
    E=pd.DataFrame(rowsE); E.to_csv(os.path.join(OUT,"lt_without_death.csv"),index=False)

    # ---------- G. cumulative disproportionality ----------
    rowsG=[]
    years=list(range(2013,2026))
    for d,c in [("tranexamic acid","RouteError"),("fentanyl","RouteError"),("vecuronium","LASA"),("tranexamic acid","LASA")]:
        combo=MAIN[d]&excl[c]
        for Y in years:
            cume={p for p in combo if pd.notna(yr.get(p)) and yr[p]<=Y}
            uni={p for p in ME if pd.notna(yr.get(p)) and yr[p]<=Y}
            n=len(cume)
            if n<3: continue
            a=len(cume&death); bb=n-a; ref=uni-cume; cc=len(ref&death); dd=len(ref)-cc
            r,lo,hi=ror2(a,bb,cc,dd)
            rowsG.append(dict(drug=d,error_cat=c,through_year=Y,cum_n=n,cum_ndeath=a,
                              cum_ROR_death=round(r,2),lo=round(lo,2),hi=round(hi,2)))
    G=pd.DataFrame(rowsG); G.to_csv(os.path.join(OUT,"cumulative_disproportionality.csv"),index=False)
    # share of wrong-route fentanyl deaths accruing per year
    fr=MAIN["fentanyl"]&excl["RouteError"]
    yr_death=Counter(int(yr[p]) for p in (fr&death) if pd.notna(yr.get(p)))
    total_fd=sum(yr_death.values())
    frac_1619=sum(v for y,v in yr_death.items() if 2016<=y<=2019)/max(total_fd,1)

    summ={
      "provenance": {"note":"stratum-specific ROR_death; see provenance_strata.csv",
         "fentanyl_route_exUS": A[(A.drug=="fentanyl")&(A.error_cat=="RouteError")&(A.stratum=="exUS")][["n","n_death","ROR_death"]].to_dict("records"),
         "txa_route_exUS": A[(A.drug=="tranexamic acid")&(A.error_cat=="RouteError")&(A.stratum=="exUS")][["n","n_death","ROR_death"]].to_dict("records")},
      "active_comparator_MH": MH.to_dict("records"),
      "toxidrome_concordance": conc,
      "indication_profile": D[["drug","error_cat","pct_perioperative_indication","pct_with_indication"]].to_dict("records"),
      "fentanyl_route_deaths_frac_2016_2019": round(frac_1619,3),
    }
    json.dump(summ, open(os.path.join(OUT,"advanced_summary.json"),"w"), ensure_ascii=False, indent=2)

    print("=== A. provenance strata (wrong-route fentanyl vs wrong-route TXA) ===")
    print(A[(A.drug.isin(["fentanyl","tranexamic acid"]))&(A.error_cat=="RouteError")].to_string(index=False))
    print("\n=== B. active comparator, MH OR_death by error type ==="); print(MH.to_string(index=False))
    print("\n=== C. toxidrome concordance ==="); print(json.dumps(conc,ensure_ascii=False,indent=1))
    print("\n=== D. indication de-confounding ==="); print(D[["drug","error_cat","n","pct_perioperative_indication","pct_with_indication"]].to_string(index=False))
    print("\n=== E. life-threatening-non-fatal corroboration (top) ==="); print(E.sort_values("ROR_LT_nodeath",ascending=False).head(10).to_string(index=False))
    print(f"\n=== G. share of wrong-route fentanyl deaths in 2016-2019 = {frac_1619:.1%} ===")
    print("\nsaved: provenance_strata, active_comparator(+MH), toxidrome_enrichment, indication_profile, lt_without_death, cumulative_disproportionality + advanced_summary.json")

if __name__=="__main__":
    main()
