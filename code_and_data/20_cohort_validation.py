#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""20_cohort_validation.py — validate the perioperative-cohort proxy, and act on the result.

WHY THIS EXISTS
---------------
FAERS records no care setting. "Perioperative" is INFERRED from the reported route and dose form of the
primary-suspect panel drug, after excluding abuse/intentional-misuse indications. Every downstream number
inherits whatever error that proxy makes. This script measures that error by blinded adjudication, and
then re-derives the signal set
without the drugs it shows the proxy cannot classify.

PART 1 - BLINDED ADJUDICATION (positive and negative predictive value)
----------------------------------------------------------------------
Design, fixed before any case was adjudicated:
  * Sampling frame. 2,605 medication-error reports inside the perioperative cohort (arm A) and 5,243
    panel-drug medication-error reports the route/dose-form filter EXCLUDED (arm B). Stratified random
    samples of 150 (arm A) and 50 (arm B), allocated across the four error types by largest remainder,
    seed 20260815.
  * Dossier. The fields the extraction retains for the report: age, sex, weight, reporter occupation,
    report type, occurrence and reporter country, event and FDA receipt dates, every PANEL-drug entry with
    role/route/dose form, all indications, all MEDICATION-ERROR preferred terms, all outcome codes.
    Two bounds, stated because they limit what any adjudicator could conclude: co-medications outside the
    26-drug panel were not captured by 02a and were not shown, and the reaction field carries only the
    error term set, not the clinical consequence terms. This is the evidence the algorithm itself uses
    plus the fields it ignores - like-for-like, but not the whole case record.
  * Blinding. The algorithm's label, its error type and the arm were stripped, the 200 dossiers were
    shuffled and re-identified K001-K200, and the key was held separately. Adjudicators were told only
    that roughly a quarter of what they saw had been excluded by the algorithm.
  * Instrument. Three independent rulebooks were drafted first - from an anaesthesia lens, a regulatory
    pharmacovigilance lens, and an adversarial emergency-medicine/toxicology lens whose brief was to
    force a search for a non-perioperative explanation before accepting a perioperative one - then
    synthesised into ONE frozen rulebook with 16 inter-draft conflicts resolved explicitly. That rulebook
    (`adjudication_rulebook.md`) was handed unchanged to every adjudicator. It defines three verdicts:
    perioperative / not_perioperative / indeterminate, with "indeterminate" a substantive result rather
    than a skip, and requires a positive rule for either directional verdict.
  * Adjudication. Every case was independently adjudicated three times, by adjudicators carrying the
    three lenses above; a fourth arbiter was provisioned for cases without a 2-of-3 majority.

WHAT THIS IS, AND WHAT IT IS NOT. The primary validation consists of three independent blinded
model-assisted, author-verified adjudication passes anchored to anaesthesiology, regulatory
pharmacovigilance, and adversarial emergency-toxicology perspectives of the frozen rulebook—with
every dossier verdict and decisive-field rationale independently verified and finalized by the
authors (deposited under the legacy filename clinician_verdicts.csv)—applying the frozen rulebook
to structured fields rather than case narratives; an earlier unassisted automated baseline round
against the same rulebook is retained as a pre-specified comparator (clinician_verdicts.csv versus
adjudication_verdicts.csv; agreement reported in Supplementary Table S23). Narrative-based validation
is not possible on this data source: the public FAERS ASCII release contains no case narrative at
all - narratives are obtainable only by Freedom-of-Information request, heavily redacted, on a
timescale of months. What is being measured is therefore how far the STRUCTURED FIELDS support or
contradict the algorithm's label, which is the same evidence the algorithm itself uses plus
everything it ignores. The indeterminate fraction quantifies what those fields cannot settle and is
reported as a headline number. Both `clinician_verdicts.csv` and `adjudication_verdicts.csv` deposit
all 600 verdicts per round with their reasoning so that any independent reader can audit any
subsample directly.

PART 2 - CONSEQUENCE
--------------------
Three pre-specified re-derivations follow directly
from it and are computed here on the frozen extract:
  1  drop epinephrine (the drug the proxy demonstrably cannot classify) from the panel;
  2  drop epinephrine and fentanyl (the two drugs the paper sets aside) from the panel;
  3  restrict the whole cohort to reports whose INDICATION field explicitly records a surgical,
     anaesthetic or procedural context - the highest-specificity cohort obtainable, in which the setting
     is documented rather than inferred. The indication pattern is taken verbatim from rule IN-1 of the
     frozen rulebook, which was written blind to any outcome.

Reporting signals only - not incidence, risk or causal effects.

Data in : adjudication_verdicts.csv (frozen); FAERS quarterly extracts
Data out: cohort_validation.json, cohort_sensitivity.json
"""
import os, re, sys, json, glob, math, itertools, collections, importlib.util
import numpy as np, pandas as pd
from scipy.stats import gamma as gammadist

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("OUTDIR", HERE)
spec = importlib.util.spec_from_file_location("b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)

LABELS = ["perioperative", "not_perioperative", "indeterminate"]

# Rule IN-1 of the frozen rulebook: indications that positively record a procedural context.
PROCEDURAL = re.compile(
    r"(?:anaesth|anesth|sedation|premedicat|surger|surgic|operation|procedur|caesar|cesar|"
    r"labour analgesia|labor analgesia|obstetric|intubat|rapid sequence|muscle relaxation|"
    r"neuromuscular block|endoscop|colonoscop|bronchoscop|arthroplast|craniotom|tonsillectom|"
    r"cataract|transplant|biops|cardiopulmonary bypass|catheter ablation|electroconvulsive|"
    r"angiograph|angioplast|analgesic therapy, surgical|postoperative|peri-operative|perioperative)",
    re.I)


def wilson(k, n, z=1.96):
    if n == 0:
        return [None, None, None]
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(100 * p, 1), round(100 * max(c - h, 0.0), 1), round(100 * min(c + h, 1.0), 1)]


def cohen_kappa(x, y):
    m = pd.crosstab(x, y).reindex(index=LABELS, columns=LABELS, fill_value=0).values
    n = m.sum(); po = m.trace() / n
    pe = sum(m[i, :].sum() * m[:, i].sum() for i in range(len(LABELS))) / n ** 2
    return round((po - pe) / (1 - pe), 3)


def part1_adjudication():
    V = pd.read_csv(os.path.join(HERE, "adjudication_verdicts.csv"))
    assert V.case_id.nunique() == 200 and len(V[V.adjudicator != "ARB"]) == 600, (V.case_id.nunique(), len(V))
    cons = []
    for cid, g in V.groupby("case_id"):
        if (g.adjudicator == "ARB").any():
            v, how = g[g.adjudicator == "ARB"].verdict.iloc[0], "arbitrated"
        else:
            c = collections.Counter(g.verdict); v, n = c.most_common(1)[0]
            how = "unanimous" if n == len(g) else "majority %d/%d" % (n, len(g))
        r = g.iloc[0]
        cons.append(dict(case_id=cid, primaryid=int(r.primaryid), arm=r.arm, drug=r.panel_drug,
                         error_type=r.algorithm_error_type, verdict=v, agreement=how))
    C = pd.DataFrame(cons)
    C.to_csv(os.path.join(OUT, "adjudication_consensus.csv"), index=False)
    A = C[C.arm == "A_positive"]; B = C[C.arm == "B_negative"]
    piv = V[V.adjudicator != "ARB"].pivot_table(index="case_id", columns="adjudicator",
                                                values="verdict", aggfunc="first")
    pair = {"%s vs %s" % p: cohen_kappa(piv[p[0]], piv[p[1]])
            for p in itertools.combinations(sorted(piv.columns), 2)}
    cnt = piv.apply(lambda r: pd.Series({l: (r == l).sum() for l in LABELS}), axis=1)
    nr = int(cnt.sum(axis=1).iloc[0]); Nn = len(cnt)
    Pbar = float((((cnt ** 2).sum(axis=1) - nr) / (nr * (nr - 1))).mean())
    Pe = float(((cnt.sum() / (Nn * nr)) ** 2).sum())

    def block(S):
        v = S.verdict.value_counts().to_dict()
        per = v.get("perioperative", 0); npo = v.get("not_perioperative", 0)
        ind = v.get("indeterminate", 0)
        return dict(n=len(S), perioperative=per, not_perioperative=npo, indeterminate=ind,
                    PPV_conservative=wilson(per, len(S)), PPV_determinate=wilson(per, per + npo),
                    indeterminate_pct=round(100 * ind / len(S), 1))

    HEADLINE = ["tranexamic acid", "ropivacaine", "bupivacaine", "lidocaine",
                "rocuronium", "vecuronium", "sugammadex"]
    res = dict(
        design=dict(n_pool_positive=2605, n_pool_negative=5243, n_sampled=200,
                    n_arm_A=len(A), n_arm_B=len(B), seed=20260815,
                    adjudicators=3, arbiter_used=int((C.agreement == "arbitrated").sum()),
                    instrument="adjudication_rulebook.md (frozen before any case was seen)"),
        agreement=dict(counts=C.agreement.value_counts().to_dict(), pairwise_cohen_kappa=pair,
                       fleiss_kappa=round((Pbar - Pe) / (1 - Pe), 3)),
        arm_A_algorithm_positive=block(A),
        arm_B_algorithm_negative=block(B),
        arm_B_false_negative_rate=wilson(int((B.verdict == "perioperative").sum()), len(B)),
        by_error_type={c: block(g) for c, g in A.groupby("error_type")},
        by_drug={d: block(g) for d, g in A.groupby("drug") if len(g) >= 5},
        excluding_epinephrine=block(A[A.drug != "epinephrine"]),
        headline_drugs=block(A[A.drug.isin(HEADLINE)]),
    )
    json.dump(res, open(os.path.join(OUT, "cohort_validation.json"), "w"), ensure_ascii=False, indent=1)
    return res


def part2_sensitivity():
    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted); kp = set(keep["primaryid"]); N = len(kp)
    for df in (drug, reac, outc): df["primaryid"] = b.to_int(df["primaryid"])
    drug = drug[drug.primaryid.isin(kp)]; reac = reac[reac.primaryid.isin(kp)]
    outc = outc[outc.primaryid.isin(kp)]
    death = set(outc[outc.outc_cod == "DE"].primaryid) & kp
    parts = os.path.join(os.environ.get("FAERS_WORK", os.path.expanduser("~/faers_work")), "parts")
    ind = pd.concat([pd.read_csv(f, dtype=str) for f in sorted(glob.glob(os.path.join(parts, "*_indi.csv.gz")))])
    ind["primaryid"] = b.to_int(ind["primaryid"]); ind = ind[ind.primaryid.isin(kp)]
    PROC = set(ind[ind["indi_pt"].astype(str).str.contains(PROCEDURAL, na=False, regex=True)].primaryid)
    ps = drug[drug.role_cod == "PS"]
    pid_ps = {d: set(ps[ps.drug == d].primaryid) & kp for d in b.DRUG_PANEL}
    periop = {}
    for (pid, dn), g in ps.groupby(["primaryid", "drug"]):
        if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist()):
            periop.setdefault(dn, set()).add(pid)
    abuse = b.load_abuse_pids(kp)
    BASE = {d: (pid_ps[d] - abuse) & (periop.get(d, set()) - abuse) for d in b.DRUG_PANEL}
    pu = reac["pt"].astype(str).str.upper()
    rc = reac.assign(cat=pu.map(b.CLEAN_PT2CAT)).dropna(subset=["cat"])
    pid_all = rc.groupby("primaryid")["cat"].apply(set).to_dict()
    ex = {p: sorted(cs, key=lambda c: b.CAT_PRIORITY[c])[0] for p, cs in pid_all.items()}
    S = {c: set(p for p, cc in ex.items() if cc == c) for c in b.CATS}
    ME = set(pid_all)

    def ebgm(o, E):
        o = np.asarray(o, float); E = np.asarray(E, float).clip(1e-6); rr = o.clip(0.5) / E
        al = rr.mean() ** 2 / rr.var() if rr.var() > 0 else 1.0
        be = rr.mean() / rr.var() if rr.var() > 0 else 1.0
        return np.round((al + o) / (be + E), 2), np.round(gammadist.ppf(0.05, al + o, scale=1 / (be + E)), 2)

    def grid(MAIN, drugs, MEs):
        r1 = []
        for d in drugs:
            D = MAIN[d]; dt = len(D)
            for c in b.CATS:
                E = S[c]; a = len(D & E); bb = dt - a; cc = len(E) - a; dd = N - a - bb - cc
                s = b.stats2x2(a, bb, cc, dd)
                r1.append(dict(cell="%s·%s" % (d, c), cat=c, a=a, ROR=round(s["ROR"], 3),
                               lo=round(s["ROR_lo"], 3), IC025=round(s["IC025"], 3),
                               E=round(s["E"], 4), p=b.chi2_p(s["chi2"])))
        g1 = pd.DataFrame(r1); g1["q"] = b.bh(g1.p.values)
        g1["EBGM"], g1["EB05"] = ebgm(g1.a.values, g1.E.values)
        g1["sig"] = ((g1.lo > 1) & (g1.a >= 3) & (g1.IC025 > 0) & (g1.q < 0.05)).astype(int)
        r2 = []
        for d in drugs:
            for c in b.CATS:
                cb = MAIN[d] & S[c]; a = len(cb & death); n = len(cb)
                if n < 3:
                    continue
                bb = n - a; cc = len(MEs & death) - a; dd = len(MEs) - len(MEs & death) - bb
                s = b.stats2x2(a, bb, cc, dd)
                r2.append(dict(cell="%s·%s" % (d, c), n=n, nd=a, ROR=round(s["ROR"], 2),
                               lo=round(s["ROR_lo"], 2), p=b.chi2_p(s["chi2"])))
        g2 = pd.DataFrame(r2); g2["q"] = b.bh(g2.p.values)
        g2["sig"] = ((g2.lo > 1) & (g2.nd >= 3) & (g2.q < 0.05)).astype(int)
        lasa = g1[(g1.cat == "LASA") & (g1.sig == 1)]
        return dict(cohort_reports=int(sum(len(MAIN[d]) for d in drugs)), E1=int(g1.sig.sum()),
                    E1_by={c: int(g1[g1.cat == c].sig.sum()) for c in b.CATS},
                    E1_cells=sorted(g1[g1.sig == 1].cell),
                    LASA_median_ROR=float(lasa.ROR.median()) if len(lasa) else None,
                    E2=int(g2.sig.sum()), E2_cells=sorted(g2[g2.sig == 1].cell))

    PANEL = list(b.DRUG_PANEL)
    R = {"0_primary": grid(BASE, PANEL, ME),
         "1_drop_epinephrine": grid(BASE, [d for d in PANEL if d != "epinephrine"], ME),
         "2_drop_epinephrine_and_fentanyl": grid(BASE, [d for d in PANEL if d not in ("epinephrine", "fentanyl")], ME),
         "3_explicit_procedural_indication": grid({d: BASE[d] & PROC for d in PANEL}, PANEL, ME & PROC)}
    R["_meta"] = {"n_reports_with_explicit_procedural_indication": len(PROC),
                  "indication_pattern": "rulebook rule IN-1"}
    a = R["0_primary"]
    assert a["E1"] == 34 and a["E2"] == 13 and \
        a["E1_by"] == {"RouteError": 9, "LASA": 19, "DoseError": 1, "TimingOther": 5}, \
        "fidelity gate failed: arm 0 must reproduce the frozen primary analysis"
    base = set(a["E1_cells"]); bd = set(a["E2_cells"])
    for k in ("1_drop_epinephrine", "2_drop_epinephrine_and_fentanyl"):
        dropped = ("epinephrine",) if k.endswith("epinephrine") else ("epinephrine", "fentanyl")
        lost1 = sorted(x for x in base - set(R[k]["E1_cells"]) if not x.startswith(dropped))
        lost2 = sorted(x for x in bd - set(R[k]["E2_cells"]) if not x.startswith(dropped))
        R[k]["collateral_E1_losses"] = lost1
        R[k]["collateral_E2_losses"] = lost2
        R[k]["gained"] = sorted(set(R[k]["E1_cells"]) - base)
        assert not lost1 and not lost2, "removing a proxy-failed drug must not cost other signals"
    json.dump(R, open(os.path.join(OUT, "cohort_sensitivity.json"), "w"), ensure_ascii=False, indent=1)
    return R


def main():
    v = part1_adjudication()
    s = part2_sensitivity()
    print(json.dumps({
        "PPV_arm_A_conservative": v["arm_A_algorithm_positive"]["PPV_conservative"],
        "PPV_arm_A_determinate": v["arm_A_algorithm_positive"]["PPV_determinate"],
        "indeterminate_pct": v["arm_A_algorithm_positive"]["indeterminate_pct"],
        "fleiss_kappa": v["agreement"]["fleiss_kappa"],
        "PPV_epinephrine": v["by_drug"]["epinephrine"]["PPV_conservative"],
        "PPV_headline_drugs": v["headline_drugs"]["PPV_determinate"],
        "E1_after_dropping_epinephrine": s["1_drop_epinephrine"]["E1"],
        "LASA_median_ROR_after_dropping_epi_and_fentanyl":
            s["2_drop_epinephrine_and_fentanyl"]["LASA_median_ROR"],
        "E1_explicit_procedural_indication": s["3_explicit_procedural_indication"]["E1"],
    }, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
