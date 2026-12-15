#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""19_meddra_taxonomy.py — anchor the error-term taxonomy to a licensed MedDRA release, audit it,
and test every conclusion against six independently-constructed error taxonomies.

WHY THIS EXISTS
---------------
The primary analysis types medication errors with a hand-curated preferred-term (PT) map
(Supplementary Tables S1-S2). This script anchors that map to a licensed MedDRA 29.0 English ASCII
distribution and does three things.

1. CROSSWALK. Every term in the map is resolved against MedDRA 29.0: is it a current PT, a term that
   has been demoted to a lowest-level term (LLT) under a renamed successor PT, or not a MedDRA term at
   all? Its PT code, its primary HLT/HLGT/SOC path and its scope in the Medication Errors SMQ
   (narrow / broad / outside) are recorded. Output: meddra_crosswalk.csv.

2. CAPTURE AUDIT. FAERS is not retrospectively re-coded, so a single MedDRA concept can appear in the
   data under both a historical and a current name (MedDRA systematically renamed "drug ..." to
   "product ..."). For every PT the map resolves to, the audit lists every LLT name under that PT that
   OCCURS IN THE DATA but is ABSENT from the map. Any such term is a capture gap: the same concept
   counted under one name and dropped under the other. Output: capture_gaps.csv.

3. SIX-ARM TAXONOMY ROBUSTNESS. Every reported signal is re-derived under six error taxonomies:
      1  frozen hand-curated map (the primary analysis)
      2  + the capture gaps of step 2 repaired
      3  + the seven Supplementary Table S5 candidate PTs (the Table S20 arm)
      4  error space defined by the Medication Errors SMQ (narrow + broad scope)
      5a error types defined STRUCTURALLY from the MedDRA hierarchy, with no hand curation:
         LASA  = HLT "Product confusion errors and issues" + HLT "Product selection errors and issues"
         route = the route-naming PTs of HLT "Product administration errors and issues"
         dose / timing = the dose- and schedule-naming PTs of the same HLT
      5b as 5a, additionally counting PTs "Wrong product administered" and "Wrong drug" as LASA, which
         the hand-curated map does but the strict hierarchy does not (MedDRA files them under
         administration, not confusion)
   Output: taxonomy_arms.json (per-arm results) and taxonomy_core.json (signals present in ALL arms).

WHAT IT NEEDS (important)
-------------------------
(a) A LICENSED MedDRA 29.0 English ASCII distribution. MedDRA is licensed by the MSSO and is NOT
    redeposited here; set MEDDRA_DIR to the MedAscii directory. The deposited outputs name only the
    study's own terms, at publication scale.
(b) A RE-EXTRACTION. 02a_download_parse.py filters the reaction file to config.BROAD_ERROR_PTS, so the
    SMQ and hierarchy terms are outside the frozen extract. Expand BROAD_ERROR_PTS to the union of the
    SMQ (narrow + broad) term expansion and the existing set, then:
        FAERS_WORK=/path/to/smq_work python 02a_download_parse.py     (54 quarters)
        MEDDRA_DIR=/path/to/MedAscii FAERS_WORK=/path/to/smq_work python 19_meddra_taxonomy.py

FIDELITY CHECK BUILT IN
-----------------------
Arm 1 is computed on the re-extracted data and must reproduce the frozen primary analysis exactly
(918,917 medication-error reports; 34 reporting signals split 9/19/1/5; 13 death-versus-non-death
signals). It does, which independently validates the whole pipeline against a second full download of
the raw FAERS files. The assertion is enforced below.

Reporting signals only - not incidence, risk or causal effects.

Data in : MedAscii/*.asc (licensed); FAERS quarterly extracts re-parsed with the SMQ capture set
Data out: meddra_crosswalk.csv, capture_gaps.csv, taxonomy_arms.json, taxonomy_core.json
"""
import os, sys, csv, json, glob, collections, importlib.util
import numpy as np, pandas as pd
from scipy.stats import gamma as gammadist

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("OUTDIR", HERE)
MD = os.environ.get("MEDDRA_DIR", "")
if not MD or not os.path.exists(os.path.join(MD, "smq_content.asc")):
    sys.exit("FATAL: set MEDDRA_DIR to a licensed MedDRA English ASCII directory (MedAscii) "
             "containing smq_list.asc / smq_content.asc / pt.asc / llt.asc / mdhier.asc. "
             "MedDRA is licensed and is not redistributed with this deposit.")

spec = importlib.util.spec_from_file_location("b", os.path.join(HERE, "02b_analyze.py"))
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)

SMQ_MEDICATION_ERRORS = "20000224"          # Medication errors (SMQ), MedDRA 29.0, top level, non-algorithmic
HLGT_MEDICATION_ERRORS = "10079145"         # Medication errors and other product use errors and issues


def _rd(fname, names):
    return pd.read_csv(os.path.join(MD, fname), sep="$", engine="python", header=None,
                       dtype=str, quoting=csv.QUOTE_NONE, names=names)


def load_meddra():
    rel = open(os.path.join(MD, "meddra_release.asc")).read().split("$")[0].strip()
    pt = _rd("pt.asc", ["pt_code", "pt_name", "nullf", "soc_code", "who", "harts", "costart",
                        "icd9", "icd9cm", "icd10", "jart", "x"])
    llt = _rd("llt.asc", ["llt_code", "llt_name", "pt_code", "who", "harts", "costart", "icd9",
                          "icd9cm", "icd10", "currency", "jart", "x"])
    hier = _rd("mdhier.asc", ["pt_code", "hlt_code", "hlgt_code", "soc_code", "pt_name", "hlt_name",
                              "hlgt_name", "soc_name", "soc_abbrev", "nullf", "pt_soc_code",
                              "primary_soc", "x"])
    smq = _rd("smq_content.asc", ["smq_code", "term_code", "term_level", "term_scope", "term_cat",
                                  "term_weight", "term_status", "version", "add_version", "x"])
    return rel, pt, llt, hier, smq


def frozen_pt_counts():
    """Reaction preferred terms and report counts in the FROZEN extract (read-only).

    The crosswalk and the capture audit are deliberately computed against the frozen extract, not the
    expanded one: a capture gap is a defect of the deposited PRIMARY analysis - a term that extract
    actually contained, sitting under a preferred term the map already resolves to, which the map
    nonetheless dropped. Terms that the frozen capture set never collected are a different question,
    and arms 3-5b are what answer it. FAERS_WORK_FROZEN overrides the location.
    """
    parts = os.path.join(os.environ.get("FAERS_WORK_FROZEN", os.path.expanduser("~/faers_work")), "parts")
    cnt = collections.Counter()
    for f in sorted(glob.glob(os.path.join(parts, "*_reac.csv.gz"))):
        cnt.update(pd.read_csv(f, dtype=str)["pt"].astype(str).str.upper())
    return cnt


def ebgm(obs, E):
    obs = np.asarray(obs, float); E = np.asarray(E, float).clip(1e-6)
    rr = obs.clip(0.5) / E
    al = rr.mean() ** 2 / rr.var() if rr.var() > 0 else 1.0
    be = rr.mean() / rr.var() if rr.var() > 0 else 1.0
    return np.round((al + obs) / (be + E), 2), np.round(gammadist.ppf(0.05, al + obs, scale=1 / (be + E)), 2)


def main():
    rel, pt, llt, hier, smq = load_meddra()
    assert rel == "29.0", f"expected MedDRA 29.0, got {rel}"
    ME = smq[smq.smq_code == SMQ_MEDICATION_ERRORS]
    nar_pt = set(ME[(ME.term_level == "4") & (ME.term_scope == "1")].term_code)
    bro_pt = set(ME[(ME.term_level == "4") & (ME.term_scope == "2")].term_code)
    assert len(nar_pt) == 93 and len(bro_pt) == 137, (len(nar_pt), len(bro_pt))

    ptname = dict(zip(pt.pt_code, pt.pt_name))
    ptcode = {n.upper(): c for n, c in zip(pt.pt_name, pt.pt_code)}
    lltrec = {}
    for r in llt.itertuples():
        lltrec.setdefault(r.llt_name.upper(), (r.llt_code, r.pt_code, r.currency))
    primary = hier[hier.primary_soc == "Y"].drop_duplicates("pt_code").set_index("pt_code")

    def names_of(codes):
        """PT names plus every LLT name beneath them - this is what makes historical FAERS
        preferred-term strings matchable against a current MedDRA release."""
        s = {ptname[c].upper() for c in codes if c in ptname}
        return s | set(llt[llt.pt_code.isin(codes)].llt_name.str.upper())

    SMQ_TERMS = names_of(nar_pt | bro_pt)
    cnt = frozen_pt_counts()
    MAP = b.CLEAN_PT2CAT
    scope = lambda c: "narrow" if c in nar_pt else ("broad" if c in bro_pt else "outside")

    # ---- 1. crosswalk -------------------------------------------------------------------------
    rows = []
    for term, cat in sorted(MAP.items()):
        if term in ptcode:
            code, status = ptcode[term], "current PT"
        elif term in lltrec:
            code, status = lltrec[term][1], "LLT (currency=%s) under successor PT" % lltrec[term][2]
        else:
            code, status = None, "not a MedDRA 29.0 term"
        h = primary.loc[code] if (code is not None and code in primary.index) else None
        rows.append(dict(term=term, study_category=cat, n_reports=cnt.get(term, 0),
                         meddra29_status=status, resolved_pt=ptname.get(code), pt_code=code,
                         smq_medication_errors=scope(code) if code else "n/a",
                         hlt=None if h is None else h.hlt_name,
                         hlgt=None if h is None else h.hlgt_name,
                         soc=None if h is None else h.soc_name))
    X = pd.DataFrame(rows)
    X.to_csv(os.path.join(OUT, "meddra_crosswalk.csv"), index=False)
    dead = X[X.n_reports == 0]
    assert set(dead.term) == set(X[X.meddra29_status == "not a MedDRA 29.0 term"].term), \
        "terms with no data should be exactly the terms that are not MedDRA terms"

    # ---- 2. capture-gap audit ----------------------------------------------------------------
    mapped_pts = {r.pt_code for r in X.itertuples() if isinstance(r.pt_code, str)}
    gaps = []
    for c in sorted(mapped_pts):
        for r in llt[llt.pt_code == c].itertuples():
            nm = r.llt_name.upper()
            if nm in MAP or cnt.get(nm, 0) == 0:
                continue
            gaps.append(dict(missing_term=r.llt_name, n_reports=cnt[nm], under_pt=ptname.get(c),
                             pt_code=c, llt_currency=r.currency,
                             mapped_synonym=";".join(sorted(
                                 t for t in MAP if ptcode.get(t) == c or
                                 (t in lltrec and lltrec[t][1] == c)))))
    G = pd.DataFrame(gaps).sort_values("n_reports", ascending=False) if gaps else pd.DataFrame(
        columns=["missing_term", "n_reports", "under_pt", "pt_code", "llt_currency", "mapped_synonym"])
    G.to_csv(os.path.join(OUT, "capture_gaps.csv"), index=False)
    GAPMAP = {r.missing_term.upper(): MAP[r.mapped_synonym.split(";")[0]] for r in G.itertuples()}

    # ---- 3. six taxonomy arms ----------------------------------------------------------------
    H = hier[hier.hlgt_code == HLGT_MEDICATION_ERRORS].drop_duplicates("pt_code")
    n2c = {n: c for c, n in zip(H.pt_code, H.pt_name)}
    code_of = lambda names: {n2c[x] for x in names if x in n2c}
    CONF = set(H[H.hlt_name.isin(["Product confusion errors and issues",
                                  "Product selection errors and issues"])].pt_code)
    DEVICE = code_of(["Device use confusion", "Wrong device selected", "Drug administered in wrong device",
                      "Incorrect dose administered by device", "Drug dose omission by device"])
    ROUTE = code_of(["Incorrect route of product administration", "Unknown route of product administration",
                     "Product administered at inappropriate site", "Paravenous drug administration"])
    DOSE = code_of(["Accidental overdose", "Accidental underdose", "Extra dose administered",
                    "Incorrect dosage administered", "Incorrect dose administered",
                    "Incorrect dose administered by product", "Increased dose administered",
                    "Unadjusted dose administered", "Incorrect drug administration rate",
                    "Drug dose titration not performed"])
    TIME = code_of(["Inappropriate schedule of product administration",
                    "Inappropriate schedule of product discontinuation",
                    "Incorrect product administration duration", "Product administration interrupted",
                    "Product dose omission in error", "Product dose omission issue",
                    "Failure to suspend medication", "Booster dose missed"])
    HLT_MAP = {}
    for codes, cat in ((CONF - DEVICE, "LASA"), (ROUTE, "RouteError"),
                       (DOSE - DEVICE, "DoseError"), (TIME, "TimingOther")):
        for c in codes:
            HLT_MAP.update({n: cat for n in names_of({c})})
    HLT_MAP_B = dict(HLT_MAP)
    for x in ("Wrong product administered", "Wrong drug"):
        if x in n2c:
            HLT_MAP_B.update({n: "LASA" for n in names_of({n2c[x]})})
    ADD7 = {"INAPPROPRIATE SCHEDULE OF PRODUCT ADMINISTRATION": "TimingOther",
            "INAPPROPRIATE SCHEDULE OF DRUG ADMINISTRATION": "TimingOther",
            "INCORRECT PRODUCT ADMINISTRATION DURATION": "TimingOther",
            "PRODUCT ADMINISTRATION INTERRUPTED": "TimingOther",
            "PRODUCT DOSE OMISSION": "DoseError",
            "PRODUCT DOSE OMISSION IN ERROR": "DoseError",
            "INJECTION SITE EXTRAVASATION": "RouteError"}

    demo, drug, reac, outc, deleted = b.load_parts()
    keep = b.dedup(demo, deleted); kp = set(keep["primaryid"]); N = len(kp)
    for df in (drug, reac, outc): df["primaryid"] = b.to_int(df["primaryid"])
    drug = drug[drug.primaryid.isin(kp)]; reac = reac[reac.primaryid.isin(kp)]
    outc = outc[outc.primaryid.isin(kp)]
    death = set(outc[outc.outc_cod == "DE"].primaryid) & kp
    ps = drug[drug.role_cod == "PS"]
    pid_ps = {d: set(ps[ps.drug == d].primaryid) & kp for d in b.DRUG_PANEL}
    periop = {}
    for (pid, dn), g in ps.groupby(["primaryid", "drug"]):
        if b.perioperative_flag(g["route"].tolist(), g["dose_form"].tolist()):
            periop.setdefault(dn, set()).add(pid)
    abuse = b.load_abuse_pids(kp)
    MAIN = {d: (pid_ps[d] - abuse) & (periop.get(d, set()) - abuse) for d in b.DRUG_PANEL}
    pu = reac["pt"].astype(str).str.upper()

    def run(MP, space=None):
        rc = reac.assign(cat=pu.map(MP)).dropna(subset=["cat"])
        pid_all = rc.groupby("primaryid")["cat"].apply(set).to_dict()
        ex = {p: sorted(cs, key=lambda c: b.CAT_PRIORITY[c])[0] for p, cs in pid_all.items()}
        S = {c: set(p for p, cc in ex.items() if cc == c) for c in b.CATS}
        MEspace = set(reac[pu.isin(space)].primaryid) if space is not None else set(pid_all)
        r1 = []
        for d in b.DRUG_PANEL:
            D = MAIN[d]; dt = len(D)
            for c in b.CATS:
                E = S[c]; a = len(D & E); bb = dt - a; cc = len(E) - a; dd = N - a - bb - cc
                s = b.stats2x2(a, bb, cc, dd)
                r1.append(dict(cell="%s·%s" % (d, c), cat=c, a=a, ROR=round(s["ROR"], 3),
                               ROR_lo=round(s["ROR_lo"], 3), IC025=round(s["IC025"], 3),
                               E=round(s["E"], 4), p=b.chi2_p(s["chi2"])))
        g1 = pd.DataFrame(r1); g1["q"] = b.bh(g1.p.values)
        g1["EBGM"], g1["EB05"] = ebgm(g1.a.values, g1.E.values)
        g1["sig"] = ((g1.ROR_lo > 1) & (g1.a >= 3) & (g1.IC025 > 0) & (g1.q < 0.05)).astype(int)
        r2 = []
        for d in b.DRUG_PANEL:
            for c in b.CATS:
                cb = MAIN[d] & S[c]; a = len(cb & death); n = len(cb)
                if n < 3:
                    continue
                bb = n - a; cc = len(MEspace & death) - a
                dd = len(MEspace) - len(MEspace & death) - bb
                s = b.stats2x2(a, bb, cc, dd)
                r2.append(dict(cell="%s·%s" % (d, c), n=n, nd=a, ROR=round(s["ROR"], 2),
                               lo=round(s["ROR_lo"], 2), p=b.chi2_p(s["chi2"])))
        g2 = pd.DataFrame(r2); g2["q"] = b.bh(g2.p.values)
        g2["sig"] = ((g2.lo > 1) & (g2.nd >= 3) & (g2.q < 0.05)).astype(int)
        lasa = g1[(g1.cat == "LASA") & (g1.sig == 1)]
        return dict(ME=len(MEspace), E1=int(g1.sig.sum()),
                    E1_by={c: int(g1[g1.cat == c].sig.sum()) for c in b.CATS},
                    E1_cells=sorted(g1[g1.sig == 1].cell),
                    LASA_median_ROR=float(lasa.ROR.median()) if len(lasa) else None,
                    E2=int(g2.sig.sum()), E2_cells=sorted(g2[g2.sig == 1].cell),
                    E2_nonfentanyl=int(g2[(g2.sig == 1) & (~g2.cell.str.startswith("fentanyl"))].shape[0]))

    M1 = dict(MAP); M2 = dict(M1, **GAPMAP); M3 = dict(M2, **ADD7)
    ARMS = {"1_frozen_hand_curated": run(M1),
            "2_capture_gaps_repaired": run(M2),
            "3_plus_seven_candidate_PTs": run(M3),
            "4_SMQ_medication_errors_space": run(M2, space=SMQ_TERMS),
            "5a_MedDRA_hierarchy_structural": run(HLT_MAP),
            "5b_hierarchy_plus_wrong_product": run(HLT_MAP_B)}

    a1 = ARMS["1_frozen_hand_curated"]
    assert a1["ME"] == 918917 and a1["E1"] == 34 and a1["E2"] == 13 and \
        a1["E1_by"] == {"RouteError": 9, "LASA": 19, "DoseError": 1, "TimingOther": 5}, \
        "fidelity gate failed: arm 1 must reproduce the frozen primary analysis exactly"

    ARMS["_meta"] = {"meddra_version": rel, "smq_code": SMQ_MEDICATION_ERRORS,
                     "smq_narrow_PT": len(nar_pt), "smq_broad_PT": len(bro_pt),
                     "hlgt_code": HLGT_MEDICATION_ERRORS,
                     "n_map_terms": len(MAP), "n_map_terms_with_data": int((X.n_reports > 0).sum()),
                     "n_terms_not_in_meddra29": int((X.meddra29_status == "not a MedDRA 29.0 term").sum()),
                     "n_capture_gaps": int(len(G)), "capture_gap_reports": int(G.n_reports.sum()) if len(G) else 0,
                     "fidelity_arm1_reproduces_frozen": True}
    json.dump(ARMS, open(os.path.join(OUT, "taxonomy_arms.json"), "w"), ensure_ascii=False, indent=1)

    arms = {k: v for k, v in ARMS.items() if k != "_meta"}
    e1 = [set(v["E1_cells"]) for v in arms.values()]; e2 = [set(v["E2_cells"]) for v in arms.values()]
    c1 = set.intersection(*e1); c2 = set.intersection(*e2)
    core = {"n_arms": len(arms),
            "E1_core": sorted(c1), "E1_union": sorted(set.union(*e1)),
            "E1_core_by_type": dict(collections.Counter(x.split("·")[1] for x in c1)),
            "E2_core": sorted(c2), "E2_union": sorted(set.union(*e2)),
            "E2_core_by_type": dict(collections.Counter(x.split("·")[1] for x in c2)),
            "LASA_signals_per_arm": {k: v["E1_by"]["LASA"] for k, v in arms.items()},
            "LASA_median_ROR_per_arm": {k: v["LASA_median_ROR"] for k, v in arms.items()},
            "arm_support_E2": {x: sorted(k for k, v in arms.items() if x in v["E2_cells"])
                               for x in sorted(set.union(*e2))}}
    json.dump(core, open(os.path.join(OUT, "taxonomy_core.json"), "w"), ensure_ascii=False, indent=1)
    print(json.dumps({"meta": ARMS["_meta"], "core_E1_by_type": core["E1_core_by_type"],
                      "core_E2_by_type": core["E2_core_by_type"],
                      "LASA_per_arm": core["LASA_signals_per_arm"]}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
