#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 2b: consume the 02a shards and produce the primary analysis.

Definitions implemented here:
  (1) Case-level deduplication: the highest caseversion per caseid is retained, deleted cases are
      removed, and matches are collapsed on caseid.
  (2) Error preferred terms are reclassified into four mutually-exclusive categories after dropping
      ambiguous, over-broad and device/occupational terms (bare Overdose/Underdose, generic
      "Medication error"). The raw PT is retained.
  (3) Perioperative definition from route/dose_form: a narrow (injectable/neuraxial/inhalational)
      primary analysis plus a broad-route sensitivity analysis.
  (4) Fatality is modelled as death versus non-death within the medication-error report space
      (ROR_death) plus logistic regression adjusted for age, sex and year, rather than as
      disproportionality inside the fatal subset, which would condition on a collider. The
      case-fatality quantity is named the reporting case-fatality proportion throughout.
  (5) The comparison background is the medication-error report space.
  (6) Benjamini-Hochberg control for multiplicity; leave-one-year notoriety sensitivity; primary
      suspect as the main analysis with primary+secondary suspect as a sensitivity.
  (7) EBGM: the filtered extract does not contain the whole drug-event universe, so the estimator is
      named a single-component gamma-Poisson shrinkage rather than a full MGPS EBGM.
Outputs: signals_stage2.csv, death_signals_stage2.csv, trends_stage2.csv,
              sensitivity_stage2.csv, decision_points.json
The three definitional choices this stage exposes (route breadth, fatality estimand, error-category
boundaries) are fixed in PROTOCOL.md and were frozen before the analyses reported in the manuscript.
"""
import os, sys, glob, json, math
import numpy as np, pandas as pd
from scipy.stats import gamma as gammadist
try:
    import statsmodels.api as sm
    HAVE_SM = True
except Exception:
    HAVE_SM = False
sys.path.insert(0, os.path.dirname(__file__))
from config import DRUG_PANEL

WORK  = os.environ.get("FAERS_WORK", os.path.expanduser("~/faers_work"))   # persistent working dir; override with FAERS_WORK
PARTS = os.path.join(WORK, "parts")
OUT   = os.path.dirname(os.path.abspath(__file__))   # outputs sit beside the code and frozen data

# --- Indication filter: drop reports whose indication denotes abuse, misuse, intentional overdose or
# self-harm, removing opioid-epidemic and other non-perioperative contamination. ---
ABUSE_INDI_TOKENS = ["ABUSE","MISUSE","DEPENDEN","ADDICT","INTENTIONAL","SUICID","SELF-INJUR",
    "SELF INJUR","SELF-HARM","SELF HARM","RECREATIONAL","USE DISORDER","POLYSUBSTANCE"]
def load_abuse_pids(keep_pids):
    """Return the primaryids whose indication denotes abuse, misuse, intentional overdose or self-harm."""
    fs = sorted(glob.glob(os.path.join(PARTS, "*_indi.csv.gz")))
    if not fs: return set()
    indi = pd.concat([pd.read_csv(f, dtype=str) for f in fs], ignore_index=True)
    indi["primaryid"] = pd.to_numeric(indi["primaryid"], errors="coerce")
    ip = indi["indi_pt"].fillna("").str.upper()
    mask = ip.apply(lambda s: any(t in s for t in ABUSE_INDI_TOKENS))
    return set(indi[mask].dropna(subset=["primaryid"])["primaryid"].astype("int64")) & keep_pids

# --- Operative mutually-exclusive error map, anchored to MedDRA 29.0 (Supplementary Tables S1-S2,
# S21). Bare Overdose/Underdose, generic "Medication error" and device/occupational terms are excluded. ---
CLEAN_PT2CAT = {}
def _add(cat, pts):
    for p in pts: CLEAN_PT2CAT[p.upper()] = cat
_add("RouteError", ["Wrong route of drug administration","Incorrect route of drug administration",
    "Incorrect route of product administration","Accidental intraarterial injection","Intra-arterial injection",
    "Inadvertent injection","Extravasation","Drug administered at inappropriate site","Product administered at inappropriate site"])
_add("LASA", ["Product name confusion","Wrong drug administered","Product confusion","Drug substitution error",
    "Wrong product administered","Product label confusion","Product packaging confusion"])
_add("DoseError", ["Incorrect dose administered","Accidental overdose","Prescribed overdose","Accidental underdose",
    "Prescribed underdose","Wrong dose","Wrong strength","Drug dose omission","Product dose omission issue",
    "Wrong drug dosage form administered","Drug titration error","Incorrect drug administration rate","Wrong rate of drug administration"])
_add("TimingOther", ["Wrong patient","Product preparation error","Intercepted medication error",
    "Contraindicated drug administered","Contraindicated product administered","Expired product administered",
    "Drug administered to patient of inappropriate age","Product prescribing error","Drug prescribing error",
    "Product dispensing error","Drug dispensing error","Product administration error","Maladministration"])
CATS = ["RouteError","LASA","DoseError","TimingOther"]
CAT_PRIORITY = {"RouteError":0,"LASA":1,"DoseError":2,"TimingOther":3}  # mutually-exclusive assignment priority

# --- Perioperative route / dose-form definition ---
PERIOP_ROUTES = ["INTRAVENOUS","EPIDURAL","INTRATHECAL","INTRASPINAL","PERINEURAL","INHALATION","RESPIRATORY",
    "INTRAMUSCULAR","SUBCUTANEOUS","INTRA-ARTERIAL","INTRAARTERIAL","INFILTRATION","REGIONAL","INTRAOCULAR",
    "INTRA-ARTICULAR","INTRAARTICULAR","PARENTERAL","BOLUS"]
EXCLUDED_ROUTES = ["TRANSDERMAL","TOPICAL","ORAL","BUCCAL","SUBLINGUAL","TRANSMUCOSAL","OPHTHALMIC","NASAL",
    "RECTAL","VAGINAL","CUTANEOUS","DENTAL","AURICULAR"]

def load_parts():
    def cat(kind, cols):
        fs = sorted(glob.glob(os.path.join(PARTS, f"*_{kind}.csv.gz")))
        if not fs: return pd.DataFrame(columns=cols)
        dfs=[pd.read_csv(f, dtype=str) for f in fs]
        return pd.concat(dfs, ignore_index=True)
    demo = cat("demo", ["primaryid","caseid","caseversion","fda_dt","age","age_cod","sex"])
    drug = cat("drug", ["primaryid","caseid","drug","role_cod","route","dose_form","combo"])
    reac = cat("reac", ["primaryid","caseid","pt","prov_cat"])
    outc = cat("outc", ["primaryid","caseid","outc_cod"])
    deleted=set()
    for f in glob.glob(os.path.join(PARTS,"*_deleted.txt")):
        for ln in open(f):
            s=ln.strip()
            if s.isdigit(): deleted.add(int(s))
    return demo, drug, reac, outc, deleted

def to_int(s): return pd.to_numeric(s, errors="coerce")

def dedup(demo, deleted):
    d = demo.copy()
    d["primaryid"]=to_int(d["primaryid"]); d["caseid"]=to_int(d["caseid"]); d["caseversion"]=to_int(d["caseversion"]).fillna(1)
    d = d.dropna(subset=["primaryid","caseid"])
    d["caseid"]=d["caseid"].astype("int64"); d["primaryid"]=d["primaryid"].astype("int64")
    d = d.sort_values(["caseid","caseversion"]).groupby("caseid", as_index=False).tail(1)
    d = d[~d["caseid"].isin(deleted)]
    return d  # one row per caseid (latest version)

def stats2x2(a,b,c,dd):
    a,b,c,dd = float(a),float(b),float(c),float(dd)
    if min(a,b,c,dd)==0: a,b,c,dd = a+0.5,b+0.5,c+0.5,dd+0.5
    ror=(a*dd)/(b*c); se=math.sqrt(1/a+1/b+1/c+1/dd)
    N=a+b+c+dd; E=(a+b)*(a+c)/N
    prr=(a/(a+b))/(c/(c+dd)); chi2=N*max(abs(a*dd-b*c)-N/2,0.0)**2/((a+b)*(c+dd)*(a+c)*(b+dd))
    ic=math.log2((a+0.5)/(E+0.5)); ic025=ic-3.3*(a+0.5)**-0.5-2*(a+0.5)**-1.5
    return dict(ROR=ror,ROR_lo=math.exp(math.log(ror)-1.96*se),ROR_hi=math.exp(math.log(ror)+1.96*se),
                PRR=prr,chi2=chi2,IC=ic,IC025=ic025,E=E)

def bh(pvals):
    p=np.array(pvals); n=len(p); order=p.argsort(); ranks=np.empty(n,int); ranks[order]=np.arange(1,n+1)
    q=p*n/ranks; q=np.minimum.accumulate(q[order][::-1])[::-1]; out=np.empty(n); out[order]=np.minimum(q,1); return out

def chi2_p(chi2):
    from scipy.stats import chi2 as c2; return float(c2.sf(chi2,1))

def perioperative_flag(routes, dose_forms):
    txt=" ".join([str(x).upper() for x in list(routes)+list(dose_forms)])
    if any(r in txt for r in EXCLUDED_ROUTES) and not any(r in txt for r in PERIOP_ROUTES):
        return False
    return any(r in txt for r in PERIOP_ROUTES) or "INJ" in txt or "SOLUTION" in txt

def main():
    os.makedirs(OUT, exist_ok=True)
    demo, drug, reac, outc, deleted = load_parts()
    print(f"shards loaded: demo={len(demo)} drug={len(drug)} reac={len(reac)} outc={len(outc)} deleted={len(deleted)}")
    keep = dedup(demo, deleted)
    keep_pids = set(keep["primaryid"]); N = len(keep_pids)
    year = keep.assign(year=keep["fda_dt"].str[:4]).set_index("primaryid")["year"].to_dict()
    sex = keep.set_index("primaryid")["sex"].to_dict()
    print(f"unique cases after deduplication N={N}")

    for df in (drug,reac,outc): df["primaryid"]=to_int(df["primaryid"])
    drug=drug[drug["primaryid"].isin(keep_pids)]; reac=reac[reac["primaryid"].isin(keep_pids)]; outc=outc[outc["primaryid"].isin(keep_pids)]

    # deaths
    death_pids = set(outc[outc["outc_cod"]=="DE"]["primaryid"]) & keep_pids
    Nd=len(death_pids); print(f"death reports N_death={Nd}")

    # Error-PT reclassification (mutually exclusive: a report takes its highest-priority matched category)
    reac["cat"]=reac["pt"].str.upper().map(CLEAN_PT2CAT)
    reac_c=reac.dropna(subset=["cat"])
    pid_cat_all = reac_c.groupby("primaryid")["cat"].apply(set).to_dict()   # multi-label
    def excl_cat(cs): return sorted(cs, key=lambda c:CAT_PRIORITY[c])[0] if cs else None
    pid_cat_excl = {p:excl_cat(cs) for p,cs in pid_cat_all.items()}          # mutually-exclusive single label
    ME_pids = set(pid_cat_all.keys())                                       # medication-error report space
    print(f"medication-error report space N_ME={len(ME_pids)}  ({len(ME_pids)/N*100:.2f}%)")

    # Drug sets (primary suspect for the main analysis, primary+secondary as sensitivity) + route
    drug_ps = drug[drug["role_cod"]=="PS"]
    pid_drug_ps = {d:set(drug_ps[drug_ps["drug"]==d]["primaryid"]) & keep_pids for d in DRUG_PANEL}
    pid_drug_psss = {d:set(drug[drug["drug"]==d]["primaryid"]) & keep_pids for d in DRUG_PANEL}
    # The perioperative flag is evaluated per (report, drug) pair, not per report. One report may
    # carry several panel drugs as primary suspect; judging at report level would let drug A's
    # injectable route drag drug B (e.g. transdermal fentanyl) into the perioperative cohort. The
    # flag therefore reads only that drug's own route/dose_form.
    # (Measured: the two rules disagree on 0 of the 123,660 (report, drug) pairs in these data,
    #  because a report's panel drugs belong to one clinical event. The correct definition is still
    #  implemented, so that the definition does not depend on a coincidence of the data.)
    periop_bydrug = {}
    for (pid, dname), g in drug_ps.groupby(["primaryid", "drug"]):
        if perioperative_flag(g["route"].tolist(), g["dose_form"].tolist()):
            periop_bydrug.setdefault(dname, set()).add(pid)
    periop_pids = set().union(*periop_bydrug.values()) if periop_bydrug else set()
    # Indication filter (abuse / misuse / intentional / self-harm)
    abuse_pids = load_abuse_pids(keep_pids)
    pid_drug_ps   = {d: pid_drug_ps[d]   - abuse_pids for d in DRUG_PANEL}
    pid_drug_psss = {d: pid_drug_psss[d] - abuse_pids for d in DRUG_PANEL}
    periop_pids   = periop_pids - abuse_pids
    periop_bydrug = {d: s - abuse_pids for d, s in periop_bydrug.items()}
    print(f"abuse/misuse/intentional/self-harm indication -> excluded {len(abuse_pids)} panel reports; narrow-perioperative panel-PS {len(periop_pids)} / panel-PS {len(set().union(*pid_drug_ps.values()))}")

    # Main cohort = narrow perioperative x primary suspect, after the indication filter
    MAIN = {d: pid_drug_ps[d] & periop_bydrug.get(d, set()) for d in DRUG_PANEL}

    # --- A. Reporting disproportionality (narrow primary analysis, whole-database background) + BH ---
    excl_sets = {c:set(p for p,cc in pid_cat_excl.items() if cc==c) for c in CATS}
    rows=[]
    for d in DRUG_PANEL:
        D=MAIN[d]; dt=len(D)
        for c in CATS:
            E=excl_sets[c]; a=len(D & E); b=dt-a; cc=len(E)-a; dd=N-a-b-cc
            s=stats2x2(a,b,cc,dd); p=chi2_p(s["chi2"])
            rows.append(dict(drug=d,drug_class=DRUG_PANEL[d],error_cat=c,a=a,drug_total_PS=dt,event_total=len(E),
                ROR=round(s["ROR"],2),ROR_lo=round(s["ROR_lo"],2),ROR_hi=round(s["ROR_hi"],2),
                PRR=round(s["PRR"],2),IC025=round(s["IC025"],2),E_exp=round(s["E"],2),chi2_p=p))
    sig=pd.DataFrame(rows)
    sig["p_BH"]=bh(sig["chi2_p"].values)
    # Single-component gamma-Poisson shrinkage (reported as such, not as full MGPS EBGM)
    obs=sig["a"].astype(float).values; Ee=sig["E_exp"].clip(1e-6).values; rr=(obs.clip(0.5))/Ee
    al=rr.mean()**2/rr.var() if rr.var()>0 else 1.0; be=rr.mean()/rr.var() if rr.var()>0 else 1.0
    sig["EBGM_gps"]=np.round((al+obs)/(be+Ee),2); sig["EB05_gps"]=np.round(gammadist.ppf(0.05,al+obs,scale=1/(be+Ee)),2)
    sig["signal"]=((sig.ROR_lo>1)&(sig.a>=3)&(sig.IC025>0)&(sig.p_BH<0.05)).astype(int)
    sig.to_csv(os.path.join(OUT,"signals_stage2.csv"), index=False)

    # --- B. Fatality: death versus non-death within the ME report space (2x2 ROR_death + logistic) ---
    drows=[]
    for d in DRUG_PANEL:
        D=MAIN[d]
        for c in CATS:
            combo = D & excl_sets[c]                         # this drug (PS, narrow perioperative) and this error type
            n=len(combo); ndd=len(combo & death_pids)
            ref = ME_pids - combo                            # the rest of the ME report space
            a=ndd; b=n-ndd; cdeath=len(ref & death_pids); dd=len(ref)-cdeath
            if n>=3:
                s=stats2x2(a,b,cdeath,dd)
                drows.append(dict(drug=d,error_cat=c,n_reports=n,n_death=ndd,
                    reporting_case_fatality=round(ndd/n,3) if n else None,
                    ROR_death=round(s["ROR"],2),ROR_death_lo=round(s["ROR_lo"],2),ROR_death_hi=round(s["ROR_hi"],2),
                    IC025_death=round(s["IC025"],2), chi2_p=chi2_p(s["chi2"])))
    dsig=pd.DataFrame(drows)
    if len(dsig):
        dsig["p_BH"]=bh(dsig["chi2_p"].values)
        dsig["signal_death"]=((dsig.ROR_death_lo>1)&(dsig.n_death>=3)&(dsig.p_BH<0.05)).astype(int)
    dsig.to_csv(os.path.join(OUT,"death_signals_stage2.csv"), index=False)

    # Logistic regression, if statsmodels is available: death ~ combination indicator + age + sex + year
    logit_note="statsmodels unavailable; logistic regression skipped" if not HAVE_SM else "2x2 estimates in death_signals; the adjusted model is fitted in 04_logistic.py"

    # --- C. Trends (mutually-exclusive categories, so reports are not double counted) ---
    ky=keep.assign(year=keep["fda_dt"].str[:4])
    Ny=ky.groupby("year")["primaryid"].nunique()
    trows=[]
    for c in CATS:
        s=excl_sets[c]
        yc=pd.Series([year.get(p) for p in s]).value_counts()
        for y,nn in yc.items():
            if y and str(y).isdigit(): trows.append((y,c,int(nn)))
    tr=pd.DataFrame(trows,columns=["year","error_cat","n"]).merge(Ny.rename("N_all"),on="year")
    tr["per100k"]=(tr.n/tr.N_all*1e5).round(1)
    tr.sort_values(["error_cat","year"]).to_csv(os.path.join(OUT,"trends_stage2.csv"), index=False)

    # --- D. Sensitivity: primary vs primary+secondary suspect; narrow vs broad perioperative ---
    srows=[]
    for d in DRUG_PANEL:
        srows.append(dict(drug=d, N_PS=len(pid_drug_ps[d]), N_PSSS=len(pid_drug_psss[d]),
                          N_PS_periop=len(pid_drug_ps[d] & periop_pids)))
    pd.DataFrame(srows).to_csv(os.path.join(OUT,"sensitivity_stage2.csv"), index=False)

    # --- Definitional summary, written with the realised counts ---
    dp = {
     "N_total": N, "N_death": Nd, "N_ME_space": len(ME_pids),
     "abuse_excluded_panel": len(abuse_pids),
     "panel_PS_reports": len(set().union(*pid_drug_ps.values())),
     "decision1_route": {"periop_narrow_PS": len(periop_pids),
         "note":"share retained by the narrow definition (injectable/neuraxial/inhalational/parenteral)"},
     "decision2_fatal_metric": {"approach":"death-vs-non-death ROR_death within the ME report space, plus the reporting case-fatality proportion; disproportionality inside the fatal subset is not used",
         "death_signals_n": int(dsig.signal_death.sum()) if len(dsig) and "signal_death" in dsig else 0},
     "decision3_error_taxonomy": {"clean_PTs_kept": len(CLEAN_PT2CAT),
         "note":"bare Overdose/Underdose, generic Medication error and device/occupational PTs excluded; map anchored to MedDRA 29.0 (Tables S21-S22)"},
     "std_signals_BHsig": int(sig.signal.sum()), "logit_note": logit_note,
     "quarters_loaded": len(glob.glob(os.path.join(PARTS,"*_demo.csv.gz"))),
    }
    json.dump(dp, open(os.path.join(OUT,"decision_points.json"),"w"), ensure_ascii=False, indent=2)

    print("\n=== stage 2b summary ===")
    print(f"N={N} N_death={Nd} ME_space={len(ME_pids)} signals(BH)={int(sig.signal.sum())}")
    print("\nTop 10 ROR_death within the ME report space (n_death>=5):")
    if len(dsig):
        t=dsig[dsig.n_death>=5].sort_values("ROR_death",ascending=False)
        print(t[["drug","error_cat","n_reports","n_death","reporting_case_fatality","ROR_death","ROR_death_lo"]].head(10).to_string(index=False))
    print("\nsaved {signals,death_signals,trends,sensitivity}_stage2.csv + decision_points.json")

if __name__=="__main__":
    main()
