#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 5: reproducibly generate the Supplement (PT map / adjusted ORs / sensitivity / MedDRA reconciliation / STROBE-RECORD checklist).
Output: supplement_generated.md"""
import os, importlib.util
import pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__)); RES=HERE   # read frozen data from the same directory
SUP=os.path.join(HERE,"supplement_generated.md")
WORK=os.environ.get("FAERS_WORK", os.path.expanduser("~/faers_work"))  # raw dir, used only on a full re-run; the shipped frozen CSVs are preferred
spec=importlib.util.spec_from_file_location("mod02b",os.path.join(HERE,"02b_analyze.py"))
b=importlib.util.module_from_spec(spec); spec.loader.exec_module(b)

def md_table(df, cols=None):
    cols=cols or list(df.columns)
    out=["| "+" | ".join(cols)+" |","| "+" | ".join(["---"]*len(cols))+" |"]
    for _,r in df.iterrows(): out.append("| "+" | ".join(str(r[c]) for c in cols)+" |")
    return "\n".join(out)

L=[]
L.append("---\npapersize: a4\nmargin:\n  x: 1.2cm\n  y: 1.6cm\nfontsize: 9pt\n---\n")
L.append("# Supplementary Material\n")
L.append("*Perioperative high-alert medication errors in FAERS — an error-type–centred pharmacovigilance study.*\n")
L.append("> Signal/prioritisation framing throughout, not incidence or causation. All quantities are reporting signals from deduplicated FAERS 2012Q4–2026Q1.\n")

# S1 PT→category map
L.append("\n## Supplementary Table S1. Medication-error PT → mutually-exclusive category map (MedDRA 29.0–anchored)\n")
inv={}
for pt,cat in b.CLEAN_PT2CAT.items(): inv.setdefault(cat,[]).append(pt.title())
for cat in b.CATS:
    L.append(f"**{cat}** ({len(inv.get(cat,[]))} PTs): "+"; ".join(sorted(inv.get(cat,[])))+"\n")
L.append(f"\nMutually-exclusive assignment priority: RouteError > LASA > DoseError > TimingOther. {len(b.CLEAN_PT2CAT)} PTs retained in total.")

# S2 excluded rationale
L.append("\n## Supplementary Table S2. Preferred terms deliberately excluded, with rationale\n")
ex=pd.DataFrame([
 ("Medication error (generic)","over-broad; non-specific parent term"),
 ("Overdose / Underdose (bare)","ambiguous (intent/therapeutic vs error); replaced by 'Accidental/Prescribed …'"),
 ("Wrong technique in device usage process; Wrong drug administered by device; Drug dose omission by device","device-related, not drug-administration error"),
 ("Accidental exposure to product; occupational-exposure PTs","exposure, not a perioperative administration error"),
 ("Intentional overdose/underdose/dose omission","intentional/self-harm, not unintentional medication error"),
 ("Confusional state","clinical adverse event, not a medication error (regex false-positive on 'confusion')"),
 ("Product storage error; Inability to afford medication","not an administration error"),
], columns=["Excluded PT (group)","Rationale"])
L.append(md_table(ex))

# S3 adjusted logistic
L.append("\n## Supplementary Table S3. Fatal signals — crude ROR_death vs multivariable-adjusted OR (age, sex, year)\n")
lg=pd.read_csv(os.path.join(RES,"logistic_death_stage2.csv"))
_ds=pd.read_csv(os.path.join(RES,"death_signals_stage2.csv"))[["drug","error_cat","signal_death","p_BH"]]
lg=lg.merge(_ds,on=["drug","error_cat"],how="left")
lg["signal_death"]=lg["signal_death"].fillna(0).astype(int)
lg=lg.sort_values(["signal_death","crude_ROR_death"],ascending=[False,False])
lg["BH-signif"]=lg["signal_death"].map({1:"Yes",0:"No"})
lg["crude ROR_death (95%CI)"]=lg.apply(lambda r:f"{r.crude_ROR_death} ({r.crude_lo}–{r.crude_hi})",axis=1)
lg["adjusted OR (95%CI)"]=lg.apply(lambda r:f"{r.adj_OR} ({r.adj_lo}–{r.adj_hi})",axis=1)
lg["reporting CFR"]=(lg.reporting_case_fatality*100).round(0).astype(int).astype(str)+"%"
L.append(md_table(lg.rename(columns={"error_cat":"error type"}),
    ["drug","error type","n_reports","n_death","reporting CFR","crude ROR_death (95%CI)","adjusted OR (95%CI)","BH-signif"]))
n_sig=int(lg.signal_death.sum())
L.append(f"\n**BH-signif = Yes** marks the {n_sig} combinations that are Benjamini-Hochberg–significant (the manuscript's headline set); the table also lists combinations with ≥5 deaths that did not reach BH significance. Because BH significance depends on the p-value (point estimate **and** its precision/rank), not on the point estimate alone, a combination with a higher crude ROR_death but wider confidence interval (e.g., lidocaine·dosing) can be non-significant while a lower-ROR but more precise combination (e.g., epinephrine·dosing) is significant.")
L.append("\nAdjustment model: logit(death) ~ combo + age (per 10 years, with a missingness indicator) + sex + year (centred at 2018), fitted per combination within the medication-error report space (N=918,917). The candidate leading signals are broadly unchanged after adjustment (e.g., TXA·wrong-route 6.9→5.5, TXA·LASA 10.2→9.7, vecuronium·LASA 20.1→26.7, ropivacaine·LASA 26.4→21.0) and the signal set is unchanged → the fatal signals are not explained by demographic or temporal confounding. The two fentanyl fatal signals (wrong-route 205→210, dosing 9.3→10.1) are both set aside as opioid signals: wrong-route is demonstrable opioid-overdose contamination (85% reporting case-fatality, unknown indication, young patients), and dosing, though more plausibly perioperative (21% reporting case-fatality, 28% surgical indication), still cannot be cleanly separated from opioid contamination; both are reported but not treated as a perioperative headline.")

# S4 sensitivity
L.append("\n## Supplementary Table S4. Sensitivity of signal counts across analytic definitions\n")
mc=pd.read_csv(os.path.join(RES,"signals_multicondition.csv"))
sc=mc.groupby("condition").agg(signals=("signal","sum"),combos=("drug","count")).reset_index()
namemap={"main_narrowPS":"Main: narrow perioperative route, primary suspect",
 "sensRoute_broadPS":"Sensitivity: broad route (all primary-suspect)",
 "sensRole_narrowPSSS":"Sensitivity: narrow route, primary + secondary suspect"}
sc["condition"]=sc["condition"].map(namemap)
L.append(md_table(sc,["condition","signals","combos"]))
L.append("\nMain analysis: 34 signals; the three definitions (34/33/31) are highly concordant. Full multi-algorithm (ROR/PRR/IC/EBGM) and per-combination values for the three definitions are in `signals_stage2.csv` and `signals_multicondition.csv`.")
# Leave-one-year (notoriety/Weber) sub-panel
ly=pd.read_csv(os.path.join(RES,"leave_one_year.csv"))
L.append("\n**Leave-one-year (notoriety/Weber-effect) re-estimation.** Each headline signal's ROR recomputed 13 times, each omitting one calendar year (2013–2025). All headline signals remained significant in every leave-one-year fit — i.e. no signal is an artefact of a single year's reporting surge:\n")
L.append(md_table(ly.rename(columns={"error_cat":"error type","n_fits":"n year-omitted fits","ROR_min":"ROR min","ROR_max":"ROR max","all_remain_signal":"signal in all fits"})))

# S5 MedDRA reconciliation
L.append("\n## Supplementary Table S5. MedDRA reconciliation of unmatched candidate error PTs (top by frequency)\n")
L.append("> Note: this table lists the high-frequency \"candidate error but not yet included\" preferred terms from the per-quarter 02a dump, with disposition, as recorded before the taxonomy was anchored. The error typing has since been anchored to MedDRA 29.0 and to the Medication Errors SMQ (Tables S21-S22), so the dispositions below are documentation of the original curation rather than an outstanding action. These PTs fall mainly in the **timing/dose** classes (not this paper's LASA/route headline conclusions). The seven PTs marked \"ADD (submission version)\" are **not** part of the 42-term map used for the primary analysis (which remains 42 entries, of which 34 are operative - Table S21), but they are not untested: all seven were added to the extraction and the entire signal set was re-derived under a 49-term map (Table S20) and again as arm 3 of the six-arm robustness analysis (Table S22).\n")
def dispo(pt):
    u=pt.upper()
    if "DEVICE" in u: return "exclude — device-related"
    if "INTENTIONAL" in u: return "exclude — intentional/self-harm"
    if any(k in u for k in ["STORAGE","AFFORD","CONFUSIONAL","PRESCRIBING ISSUE"]): return "exclude — not administration error"
    if any(k in u for k in ["SCHEDULE","DURATION","INTERRUPTED"]): return "ADD (submission version) — TimingOther"
    if "OMISSION" in u: return "ADD (submission version) — DoseError"
    if "EXTRAVASAT" in u: return "ADD (submission version) — RouteError"
    return "review"
try:
    _ump=os.path.join(RES,"unmatched_error_pts.csv");
    _ump=_ump if os.path.exists(_ump) else os.path.join(WORK,"unmatched_error_pts.csv")
    um=pd.read_csv(_ump).head(20)
    um["disposition"]=um["pt"].map(dispo)
    L.append(md_table(um,["pt","count","disposition"]))
except Exception:
    L.append("*(unmatched_error_pts.csv not available; see WORK/unmatched_error_pts.csv)*")

# S6 STROBE / RECORD-PE
L.append("\n## Supplementary Table S6. RECORD-PE / STROBE reporting checklist (routinely-collected pharmacovigilance data)\n")
chk=pd.DataFrame([
 ("Title/Abstract","Design (disproportionality/pharmacovigilance), database, period","Title; Abstract"),
 ("Background/Objectives","Rationale; error-type-as-unit gap; objectives","Introduction"),
 ("Data source","FAERS quarterly ASCII 2012Q4–2026Q1; public","Methods 2.1"),
 ("Deduplication","case-level, latest version, deleted-case removal","Methods 2.1"),
 ("Exposure","26-drug panel; primary-suspect; synonym dictionary","Methods 2.1"),
 ("Perioperative definition","route/dose_form narrow (main) + broad (sensitivity)","Methods 2.1"),
 ("Outcome/error typing","MedDRA PT → mutually-exclusive categories, anchored to MedDRA 29.0 (S1–S2, S21)","§2.2; S1–S2, S21"),
 ("Statistical methods","ROR/PRR/IC/EBGM + BH; death-vs-non-death ROR_death + logistic","Methods 2.3"),
 ("Bias","reporting/notoriety bias; no denominator; leave-one-year","Methods 2.3; Limitations"),
 ("Data cleaning/quantities","selection cascade with Ns","Figure 1; Results 3.1"),
 ("Main results","disproportionality + fatal signals + trends","Results 3.2–3.4; Figs 2–3"),
 ("Sensitivity","route/role/algorithm/year (S4)","Results 3.4; Fig 4; S4"),
 ("Limitations","no incidence/causation; MedDRA 29.0-anchored typing with two disclosed defects","§4.3"),
 ("Registration","no external registry entry before extraction; analyses pre-specified in `PROTOCOL.md` + frozen code; version-controlled code and data repository named in the Data-availability statement (publicly available on GitHub)","Data availability; Note S13"),
 ("Reproducibility","code + data sources public","S13"),
], columns=["Item","Content","Location"])
L.append(md_table(chk))

# ── S7–S12: deepening analyses (stages 6/6b/7) ──
def _csv(name): return pd.read_csv(os.path.join(RES, name))
L.append("\n## Supplementary Table S7. Drug-held-constant active comparator — incremental odds of death of the error itself\n")
L.append("Within each panel drug, death odds for reports carrying the error type vs the same drug's reports without a medication error; pooled across drugs by Mantel-Haenszel.\n")
mh=_csv("active_comparator_MH.csv")
mh["MH OR_death (all) [95% CI]"]=mh.apply(lambda r:f"{r.MH_OR_death} ({r.MH_OR_death_lo}–{r.MH_OR_death_hi})",axis=1)
mh["MH OR_death (excl. fentanyl) [95% CI]"]=mh.apply(lambda r:f"{r.MH_OR_death_no_fentanyl} ({r.MH_OR_death_no_fentanyl_lo}–{r.MH_OR_death_no_fentanyl_hi})",axis=1)
L.append(md_table(mh[["error_cat","k_drugs","MH OR_death (all) [95% CI]","MH OR_death (excl. fentanyl) [95% CI]"]].rename(columns={"error_cat":"error type","k_drugs":"n drugs"})))
L.append("\n95% CIs are Robins-Breslow-Greenland for the Mantel-Haenszel pooled odds ratio. The pooled wrong-route odds of death (4.0; 95% CI 3.3–4.9) is driven almost entirely by the contaminated fentanyl signal and falls to a non-significant 1.1 (0.8–1.5) once fentanyl is excluded; LASA/wrong-drug confusion carries the highest pooled within-drug incremental lethality and is the only error type whose pooled increment remains significantly elevated after excluding fentanyl (1.6; 95% CI 1.2–2.1). This is a second manifestation of the opioid contamination that also inflates the raw fatal table. A formal test of a between-type difference gives support that is real but BORDERLINE: Cochran Q across the four pooled odds ratios = 8.1 (df 3, p=0.044, I²=63%), concordant with a likelihood-ratio test from a drug-stratified logistic regression (χ² 8.6, df 3, p=0.035; `16_heterogeneity.py` → `heterogeneity_test.json`). The nominal Cochran Q reference is not exact here, and calibrating against the two reasons moves the answer in OPPOSITE directions. (i) The four type-specific estimates share, within each drug, the same error-free referent arm; a fixed-seed parametric bootstrap of that design under a FIXED-EFFECT null (10,000 replicates) makes the test mildly conservative (empirical type-I error 4.1% at a nominal 5%; calibrated p 0.035). (ii) That fixed-effect null is not what the data look like: the between-drug SD of the per-drug log odds ratio is 0.24-0.90 within error types, and a random-effects null of that size makes the nominal test ANTI-conservative (on a matched 4,000-replicate grid, type-I 4.3% at SD 0, 6.0% at SD 0.25, 11.6% at SD 0.50). The between-type difference is therefore reported as supported but borderline, and the ordering rests on the pooled estimates and their leave-one-drug-out stability rather than on this test. Per-drug detail in `active_comparator.csv`.")

L.append("\n## Supplementary Table S8. Severity gradient — disproportionality of a serious outcome (BH-significant; top 20 of 43 by ROR_serious shown; full set in `severity_gradient.csv`)\n")
sv=_csv("severity_gradient.csv"); sv=sv[sv.signal_serious==1].sort_values("ROR_serious",ascending=False).head(20)
L.append(md_table(sv[["drug","error_cat","n_reports","frac_serious","ROR_serious","ROR_death","mean_severity"]]
    .rename(columns={"error_cat":"error type","frac_serious":"serious frac"})))
L.append("\nSerious = death/life-threatening/hospitalisation/disability/congenital/required-intervention. 43 combinations were disproportionately serious (vs 13 fatal); the 20 with the highest ROR_serious are shown here and the full set of 43 is in `severity_gradient.csv`. Some are serious yet not fatal (e.g., norepinephrine·LASA); of the three exemplars named in Section 3.5, lidocaine·wrong-route (ROR_serious 7.19, 56% serious, 103 reports) ranks 24th and so appears in the frozen CSV rather than in the top-20 excerpt above.")

L.append("\n## Supplementary Table S9. Provenance-stratified fatal disproportionality (reporter type, country)\n")
pv=_csv("provenance_strata.csv")
L.append(md_table(pv.rename(columns={"error_cat":"error type","n_death":"deaths"})[["drug","error type","stratum","n","deaths","ROR_death","lo","hi"]]))
L.append("\nThe wrong-route fentanyl signal is US-restricted (ROR_death 693 US vs 8 ex-US); tranexamic acid·wrong-route is stable across strata.")

L.append("\n## Supplementary Table S10. Indication anchoring of the contested signals\n")
ip=_csv("indication_profile.csv")
L.append(md_table(ip.rename(columns={"error_cat":"error type","pct_perioperative_indication":"% perioperative indication","pct_with_indication":"% any indication","top_indications":"top indications"})))

L.append("\n## Supplementary Table S11. Life-threatening-but-non-fatal disproportionality (a corroborator scored among surviving reports)\n")
lt=_csv("lt_without_death.csv").sort_values("ROR_LT_nodeath",ascending=False)
L.append(md_table(lt.rename(columns={"error_cat":"error type","n_nonfatal":"n non-fatal","n_LT":"n LT","ROR_LT_nodeath":"ROR_LT (no death)"})))
L.append("\nComputed after removing deaths, sidestepping the death-reporting collider: tranexamic acid·wrong-route remains strongly disproportionate (62.9), whereas wrong-route fentanyl's life-threatening-non-fatal signal, though still disproportionate, is far weaker (16.5, far below its own death ROR of 205).")

L.append("\n## Supplementary Table S12. Reporter-type composition of the fatal signals\n")
rs=_csv("reporter_strata.csv").sort_values("pct_HCP",ascending=False)
L.append(md_table(rs.rename(columns={"error_cat":"error type","pct_HCP":"% health-prof.","pct_consumer":"% consumer","pct_lawyer":"% lawyer","pct_unknown":"% unknown"})))

# S13 reproducibility
L.append("\n## Supplementary Note S13. Reproducibility\n")
L.append("- Data: FAERS quarterly ASCII `https://fis.fda.gov/content/Exports/faers_ascii_<qtr>.zip` (public; downloadable by the scripts).")
L.append("- Code: `02a_download_parse.py` (superset extraction); `02b_analyze.py` (deduplication / primary-suspect / narrow route / typing / disproportionality / ROR_death / indication filter); `03_figure_data.py` (sensitivity definitions + flow counts); `04_logistic.py` (adjusted ORs); `05_supplement.py` (generates Supplementary Tables S1–S12 and Note S13 from the frozen results → `supplement_generated.md`); `06_deepening.py` (confusion pairs / severity gradient / reporter / geography / paediatric <18 subgroup → Table S16); `06b_robustness.py` (vibration-of-effects / E-value); `07_advanced.py` (provenance stratification / active comparator / indication de-confounding / life-threatening-non-fatal / cumulative disproportionality); `08_elevation.py` (literature triangulation / NRFit timeline / interception); `09_jader_replication.py` (JADER independent-database replication attempt, negative); `10_calibration.py` (empirical-null calibration, Efron/Schuemie); `11_scorecard.py` (de-confounding verdict scorecard → Table 2); `12_burden_floor.py` (documented-burden lower bound); `13_hill.py` (Bradford Hill evidence synthesis → Table S14); `14_canada_vigilance.py` (Canada Vigilance independent external validation → Note S15); `15_leave_one_drug.py` (leave-one-drug-out re-estimation of the pooled within-drug odds of death → Table S18); `17_multilabel_sensitivity.py` (pre-specified sensitivity analysis iv: mutually-exclusive versus multi-label error typing → `multilabel_sensitivity.json`, Table S19); `16_heterogeneity.py` (formal test that the error type modifies within-drug lethality: Cochran Q, a drug-stratified logistic likelihood-ratio test, and a parametric-bootstrap calibration of Q against the shared error-free referent → `heterogeneity_test.json`); `18_pt_expansion_sensitivity.py` (error-term-map sensitivity, 42 vs 49 preferred terms, on a re-extraction of the raw quarterly files → `pt_expansion_sensitivity.json`, Table S20); `19_meddra_taxonomy.py` (MedDRA 29.0 anchoring of the error-term map and the six-arm taxonomy robustness re-derivation of the whole signal set → `meddra_crosswalk.csv`, `capture_gaps.csv`, `taxonomy_arms.json`, `taxonomy_core.json`, Tables S21–S22); `20_cohort_validation.py` (blinded validation of the perioperative-cohort proxy and the pre-specified re-derivations that follow from it → `cohort_validation_clinician.json`, `cohort_validation.json`, `cohort_sensitivity.json`, Tables S23–S24); `figure1..5.py`, `figureS1.py`, `figureS2.py` (five main-text figures and two supplementary figures; Figure 5 = external corroboration, Supplementary Figure S2 = empirical-null calibration + de-confounding-protocol DAG).")
L.append("- Environment: Python venv (pandas, scipy, statsmodels, matplotlib).")
L.append("- Results: `{signals,death_signals,trends,sensitivity,signals_multicondition,logistic_death}_stage2.csv`, `confusion_pairs.csv`, `severity_gradient.csv`, `active_comparator(_MH).csv`, `provenance_strata.csv`, `indication_profile.csv`, `lt_without_death.csv`, `reporter_strata.csv`, `vibration_effects.csv`, `evalues.csv`, `cumulative_disproportionality.csv`, `pediatric_signals.csv`, `leave_one_drug.csv`, `elevation_summary.json`, `temporal_nrfit.csv`, `interception.csv`, `jader_summary.json`, `calibration_summary.json`, `scorecard_summary.json`, `burden_floor.json`, `hill_summary.json`, `canada_vigilance_summary.json`, `txa_literature_update.json`, `heterogeneity_test.json`, `multilabel_sensitivity.json`, `pt_expansion_sensitivity.json`, `meddra_crosswalk.csv`, `capture_gaps.csv`, `taxonomy_arms.json`, `taxonomy_core.json`, `cohort_validation_clinician.json`, `cohort_validation.json`, `cohort_sensitivity.json`, `clinician_verdicts.csv`, `clinician_consensus.csv`, `clinician_arbitration.csv`, `adjudication_verdicts.csv`, `adjudication_consensus.csv`, `adjudication_rulebook_conflicts.json`, `flow_counts.json`, `decision_points.json`.")
L.append("- Pre-specified analysis plan: `PROTOCOL.md`; file-level SHA-256 manifest: `DEPOSIT_MANIFEST.md` (held in the version-controlled repository named in the Data-availability statement; a DOI-archived release will be cited there in the repository).")
L.append("- Assembly of this supplement: Tables S1–S12 and Note S13 are generated by `05_supplement.py` from the frozen result files (written to `supplement_generated.md`, an intermediate build artefact that is not deposited); this file (`Supplementary_source.md`) additionally adds the per-drug detail of Table S7 and the explanatory text. Table S14 is assembled by `13_hill.py`, Note S15 by `14_canada_vigilance.py`, Table S16 by `06_deepening.py` (`pediatric_signals.csv`), Table S17 from an updated search via the official PubMed connector (each PMID individually verified, frozen in `txa_literature_update.json`), Table S18 by `15_leave_one_drug.py` (`leave_one_drug.csv`), Table S19 by `17_multilabel_sensitivity.py` (`multilabel_sensitivity.json`), Table S20 by `18_pt_expansion_sensitivity.py` (`pt_expansion_sensitivity.json`), Tables S21–S22 by `19_meddra_taxonomy.py` (`meddra_crosswalk.csv`, `capture_gaps.csv`, `taxonomy_arms.json`, `taxonomy_core.json`), and Tables S23–S24 by `20_cohort_validation.py` (`cohort_validation_clinician.json`, `cohort_validation.json`, `cohort_sensitivity.json`); Table S25 is assembled by hand from `Manuscript_source.md` and `Supplementary_source.md` against the READUS-PV guideline, and Table S26 is assembled from `config.py`. All tabulated values can be verified against the frozen data.")
L.append("- The headline numbers are reproduced offline by `run_all_checks.py` (598/598 PASS).")

open(SUP,"w").write("\n".join(L))
print("Generated", SUP, "| chars", sum(len(x) for x in L))
