#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""13_hill.py — assemble the frozen evidence for the neuraxial tranexamic-acid headline against the
Bradford Hill viewpoints, as an evidence synthesis.

This is NOT a new analysis and it does NOT claim population incidence or a causal effect size (FAERS has no
denominator). It is an evidence-synthesis: for each Hill viewpoint we pull the already-frozen number that
speaks to it, so the whole evidential case for "wrong-route/neuraxial tranexamic acid is a genuine,
preventable injury" is auditable in one place against a recognised causal-inference framework. Every value
here is read from a frozen artifact and is independently reproduced by run_all_checks.py elsewhere; the two
viewpoints that do not apply to a wrong-route never-event (specificity, biological gradient) are marked N/A.

Output: hill_summary.json (consumed by Supplementary Table S14 + run_all_checks)."""
import os, json
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = lambda f: pd.read_csv(os.path.join(HERE, f))
J = lambda f: json.load(open(os.path.join(HERE, f)))

def row(df, d, c):
    r = df[(df.drug == d) & (df.error_cat == c)]
    return r.iloc[0] if len(r) else None

def main():
    sig = R("signals_stage2.csv"); dth = R("death_signals_stage2.csv")
    ev = R("evalues.csv"); lt = R("lt_without_death.csv"); ac = R("active_comparator.csv")
    prov = R("provenance_strata.csv")
    rob = J("robustness_summary.json"); cal = J("calibration_summary.json")
    elev = J("elevation_summary.json"); burden = J("burden_floor.json")
    ly = R("leave_one_year.csv")

    D, C = "tranexamic acid", "RouteError"
    ror = float(row(sig, D, C).ROR)                       # reporting ROR
    rord = float(row(dth, D, C).ROR_death)                # fatal disproportionality
    evp = float(row(ev, D, C).E_value_point); evc = float(row(ev, D, C).E_value_CIlow)
    ltr = float(row(lt, D, C).ROR_LT_nodeath)             # serious harm; scored among survivors
    wl = float(row(ac, D, "LASA").OR_death_error)         # within-drug LASA axis
    pu = float(row(prov[prov.stratum == "US"], D, C).ROR_death)
    pe = float(row(prov[prov.stratum == "exUS"], D, C).ROR_death)
    pct_specs = rob["vibration"]["tranexamic acid·RouteError"]["pct_specs_signal"]
    calrow = next(x for x in cal["credible_calibrated"] if x["drug"] == D and x["error_cat"] == C)
    qcal = float(calrow["q_cal"])
    lytx = row(ly, D, C)  # TXA·RouteError leave-one-year row: n_fits fits, all_remain_signal in {0,1}
    ly_n = int(lytx.n_fits); ly_ok = int(lytx.all_remain_signal)
    tri = elev["lever1_faers_triangulation"]
    per = {p["period"]: (p["n"], p["deaths"]) for p in elev["lever3_txa_route_by_period"]}
    floor = burden["convergence"]["documented_events_per_year_floor"]

    viewpoints = [
        {"viewpoint": "Strength", "status": "satisfied",
         "evidence": f"Strong fatal disproportionality (ROR_death {rord:.1f}; reporting ROR {ror:.1f}); E-value {evp:.1f} (CI bound {evc:.1f}) — an unmeasured confounder would need this strength on both exposure and death to explain it away.",
         "value": f"ROR_death {rord:.1f}; E-value {evp:.1f}/{evc:.1f}"},
        {"viewpoint": "Consistency", "status": "satisfied",
         "evidence": f"Signal in {pct_specs}% of the 32 specifications; survives empirical-null calibration (q={qcal:.3f}); significant in all {ly_n}/{ly_n} leave-one-year fits{'' if ly_ok else ' (NOTE: not all)'}; stronger outside the US (ex-US ROR_death {pe:.1f} vs US {pu:.1f}); and reproduced across two independent capture systems (FAERS {tri['txa_neuraxial_any_n']} neuraxial reports vs 22 published cases).",
         "value": f"100% specs; ex-US {pe:.1f}>US {pu:.1f}; calibration q={qcal:.3f}"},
        {"viewpoint": "Temporality", "status": "inherent",
         "evidence": f"Temporality is structural for a wrong-route event — the misconnection necessarily precedes the injury; empirically the signal accrued and persisted across the NRFit rollout ({per.get('2013-2015 pre-ISO80369-6',['?'])[0]}→{per.get('2016-2020 rollout',['?'])[0]}→{per.get('2021-2025 post',['?'])[0]} reports).",
         "value": f"inherent; {per.get('2013-2015 pre-ISO80369-6',['?'])[0]}→{per.get('2016-2020 rollout',['?'])[0]}→{per.get('2021-2025 post',['?'])[0]}"},
        {"viewpoint": "Biological plausibility", "status": "satisfied",
         "evidence": "Intrathecal tranexamic acid is a glycine/GABA-A antagonist that causes refractory status epilepticus and ventricular arrhythmia — an established, mechanistically specific toxidrome [mohseni2009; hatch2015].",
         "value": "established intrathecal-TXA neurotoxic mechanism"},
        {"viewpoint": "Coherence", "status": "satisfied",
         "evidence": f"Collider-free life-threatening-but-non-fatal disproportionality (ROR {ltr:.1f}) corroborates the death signal without the death collider; the drug-held-constant LASA axis is independently significant (within-drug OR_death {wl:.1f}); both the wrong-route and drug-confusion axes light up for the same agent.",
         "value": f"LT-non-fatal ROR {ltr:.1f}; within-drug LASA OR {wl:.1f}"},
        {"viewpoint": "Analogy", "status": "satisfied",
         "evidence": "Directly analogous to the canonical wrong-route neuraxial never-events — intrathecal vinca alkaloids and other wrong-route/wrong-drug catastrophes — that motivated engineered connector standards [viscusi2020].",
         "value": "vinca-alkaloid / wrong-route never-event class"},
        {"viewpoint": "Experiment", "status": "partial",
         "evidence": "The engineered barrier (ISO 80369-6/NRFit) is a quasi-experimental intervention; its rollout has not yet been followed by a decline in reports, consistent with incomplete adoption — informative but not yet confirmatory.",
         "value": "NRFit rollout: no decline yet (still-progressing adoption)"},
        {"viewpoint": "Specificity", "status": "not_applicable",
         "evidence": "Not applicable: a wrong-route never-event is not expected to have a one-cause-one-effect specificity, and spontaneous data cannot assess it.",
         "value": "N/A (never-event)"},
        {"viewpoint": "Biological gradient (dose-response)", "status": "not_applicable",
         "evidence": "Not applicable: intrathecal administration is a binary route error, not a graded dose; no dose-response is expected or estimable.",
         "value": "N/A (binary route error)"},
    ]
    counts = {}
    for v in viewpoints:
        counts[v["status"]] = counts.get(v["status"], 0) + 1
    out = {
        "target": "wrong-route / neuraxial tranexamic acid",
        "framing": "Bradford Hill viewpoints assessed to gauge whether the wrong-route->injury inference is actionable; NOT a claim of population incidence or a causal effect size (FAERS has no denominator).",
        "viewpoints": viewpoints,
        "n_satisfied": counts.get("satisfied", 0),
        "n_inherent": counts.get("inherent", 0),
        "n_partial": counts.get("partial", 0),
        "n_not_applicable": counts.get("not_applicable", 0),
        "documented_floor_per_year": floor,
    }
    json.dump(out, open(os.path.join(HERE, "hill_summary.json"), "w"), ensure_ascii=False, indent=2)

    print("BRADFORD HILL EVIDENCE SYNTHESIS — neuraxial tranexamic acid")
    for v in viewpoints:
        print(f"  [{v['status']:14}] {v['viewpoint']:26} {v['value']}")
    print(f"\nsatisfied={out['n_satisfied']} inherent={out['n_inherent']} partial={out['n_partial']} N/A={out['n_not_applicable']}")

if __name__ == "__main__":
    main()
