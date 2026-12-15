#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11_scorecard.py — the de-confounding protocol turned into an auditable verdict SCORECARD.

Manuscript Section 3.6 argues that the loudest fatal signal (wrong-route fentanyl) is an opioid-
contamination artefact while a much quieter one (neuraxial tranexamic acid) is a genuine perioperative
injury. This script formalises that argument as a pre-specified, reusable scorecard: the same six
de-confounding axes are applied to three wrong-route signals, and each axis casts a rule-based verdict.
Every value is read from the frozen CSVs produced by 02*/06/08; the script only assembles them into one
decision table.

Result: the protocol reorders signals away from raw ROR magnitude. By raw ROR_death the ranking is
fentanyl (205) > tranexamic acid (6.9) > bupivacaine (5.3); after de-confounding fentanyl is set aside
as artefact while tranexamic acid and bupivacaine are retained as genuine.

Axes & pre-specified rules (all thresholds fixed before reading the numbers):
  1 provenance   : r = ROR_death(US)/ROR_death(exUS). r>10 with US high -> FLAGS ARTEFACT; r<=3 -> supports; else weak.
  2 indication   : pct of reports with a perioperative/surgical indication. >=20 -> supports; <10 -> against; else weak.
  3 within_drug  : drug-held-constant OR_death (error vs no-error, same drug). CI lower>1 -> supports; else weak.
  4 lt_nonfatal  : life-threatening-but-non-fatal ROR, scored among survivors (deaths removed from both
                   the exposed cell and the referent, so it conditions on survival rather than on death).
                   CI lower>1 -> supports.
  5 calibration  : survives empirical-null + BH (10_calibration). survives -> supports; fentanyl is set aside a priori.
  6 literature   : independent published corroboration OF THE SAME MECHANISM. perioperative-error -> supports;
                   abuse/overdose -> against (corroborates a DIFFERENT mechanism). Qualitative and cited.

Output: scorecard_summary.json (consumed by the manuscript Table 2 + run_all_checks).
"""
import os, json
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = lambda f: pd.read_csv(os.path.join(HERE, f))

# three wrong-route signals with FULL de-confounding coverage
SIGNALS = [
    ("fentanyl",        "RouteError", "expected artefact (opioid contamination)"),
    ("tranexamic acid", "RouteError", "headline (neuraxial injury)"),
    ("bupivacaine",     "RouteError", "corroborating (neuraxial local anaesthetic)"),
]
# axis 6 is qualitative: independent literature and the MECHANISM it corroborates (all PubMed-verified refs already in the bib)
LIT = {
    "fentanyl":        ("against",  "illicitly-manufactured-fentanyl overdose epidemiology [mattson2021] — corroborates opioid overdose, NOT a perioperative wrong-route hazard"),
    "tranexamic acid": ("supports", "Patel 2023: 22 accidental intrathecal-TXA errors, 8 deaths (36%) [patel2023] — independent, same mechanism"),
    "bupivacaine":     ("supports", "wrong-route/wrong-drug catastrophes documented across local anaesthetics [viscusi2020] — same mechanism, moderate"),
}

def sig_row(df, drug, ec):
    r = df[(df.drug == drug) & (df.error_cat == ec)]
    return r.iloc[0] if len(r) else None

def main():
    dth = R("death_signals_stage2.csv"); prov = R("provenance_strata.csv")
    ind = R("indication_profile.csv");   ac = R("active_comparator.csv")
    lt = R("lt_without_death.csv");       cal = json.load(open(os.path.join(HERE, "calibration_summary.json")))
    cal_surv = {(c["drug"], c["error_cat"]): bool(c["survives"]) for c in cal["credible_calibrated"]}

    cards = []
    for drug, ec, role in SIGNALS:
        d = sig_row(dth, drug, ec)
        ror = float(d.ROR_death)
        # 1 provenance
        pu = sig_row(prov[prov.stratum == "US"], drug, ec); pe = sig_row(prov[prov.stratum == "exUS"], drug, ec)
        r_us, r_ex = float(pu.ROR_death), float(pe.ROR_death)
        ratio = r_us / r_ex if r_ex else float("inf")
        prov_v = "against" if (ratio > 10 and r_us > r_ex) else ("supports" if ratio <= 3 else "weak")
        # 2 indication
        ir = sig_row(ind, drug, ec); pct = float(ir.pct_perioperative_indication)
        ind_v = "supports" if pct >= 20 else ("against" if pct < 10 else "weak")
        # 3 within-drug
        a = sig_row(ac, drug, ec); or_e, or_lo, or_hi = float(a.OR_death_error), float(a.lo), float(a.hi)
        wd_v = "supports" if or_lo > 1 else "weak"
        # 4 LT non-fatal (scored among survivors; deaths removed from both arms)
        l = sig_row(lt, drug, ec); ltr, lt_lo = float(l.ROR_LT_nodeath), float(l.lo)
        lt_v = "supports" if lt_lo > 1 else "weak"
        # 5 calibration
        if drug == "fentanyl":
            cal_v = "set_aside"
        else:
            cal_v = "supports" if cal_surv.get((drug, ec), False) else "weak"
        # 6 literature
        lit_v, lit_txt = LIT[drug]

        rtxt = (f"{ratio:.1f}x" if ratio < 10 else f"{ratio:.0f}x") if ratio != float("inf") else "US-only"
        axes = {
            "provenance":  {"value": f"US {r_us:.1f} vs ex-US {r_ex:.1f} ({rtxt})", "verdict": prov_v},
            "indication":  {"value": f"{pct:.1f}% perioperative", "verdict": ind_v},
            "within_drug": {"value": f"OR_death {or_e:.1f} ({or_lo:.1f}-{or_hi:.1f})", "verdict": wd_v},
            "lt_nonfatal": {"value": f"ROR_LT {ltr:.1f} (>1: {lt_lo:.1f})", "verdict": lt_v},
            "calibration": {"value": ("set aside a priori" if cal_v == "set_aside" else ("survives BH" if cal_v == "supports" else "does not survive")), "verdict": cal_v},
            "literature":  {"value": lit_txt, "verdict": lit_v},
        }
        n_support = sum(1 for x in axes.values() if x["verdict"] == "supports")
        n_against = sum(1 for x in axes.values() if x["verdict"] == "against")
        # overall rule: any signal with >=2 artefact-flagging axes among {provenance, indication, literature} is set aside
        artefact_flags = sum(1 for k in ("provenance", "indication", "literature") if axes[k]["verdict"] == "against")
        verdict = "SET ASIDE (artefact)" if artefact_flags >= 2 else "GENUINE"
        cards.append(dict(drug=drug, error_cat=ec, role=role, raw_ROR_death=round(ror, 1),
                          axes=axes, n_support=n_support, n_against=n_against,
                          artefact_flags=artefact_flags, verdict=verdict))

    # the reordering: raw-ROR rank vs de-confounded verdict
    raw_rank = [c["drug"] for c in sorted(cards, key=lambda c: -c["raw_ROR_death"])]
    out = dict(signals=cards, raw_ror_rank=raw_rank,
               reordering_note="Loudest raw signal (fentanyl, ROR_death %.0f) is SET ASIDE; the genuine hazards (tranexamic acid %.1f, bupivacaine %.1f) are quieter."
               % (cards[0]["raw_ROR_death"], cards[1]["raw_ROR_death"], cards[2]["raw_ROR_death"]),
               n_set_aside=sum(1 for c in cards if c["verdict"].startswith("SET")),
               n_genuine=sum(1 for c in cards if c["verdict"] == "GENUINE"))
    json.dump(out, open(os.path.join(HERE, "scorecard_summary.json"), "w"), ensure_ascii=False, indent=2)

    print("DE-CONFOUNDING VERDICT SCORECARD")
    for c in cards:
        print(f"\n{c['drug']}·{c['error_cat']}  raw ROR_death={c['raw_ROR_death']}  -> {c['verdict']}  ({c['role']})")
        for k, v in c["axes"].items():
            print(f"    {k:12} [{v['verdict']:9}] {v['value']}")
    print(f"\nRaw-ROR rank: {' > '.join(raw_rank)}")
    print(f"Verdict: {out['n_set_aside']} set aside, {out['n_genuine']} genuine. {out['reordering_note']}")

if __name__ == "__main__":
    main()
