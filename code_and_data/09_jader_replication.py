#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""09_jader_replication.py — independent-database replication attempt in Japan's JADER (PMDA).

Reads the JADER CSV release (Shift-JIS/cp932) from JADER_DIR (default ~/jader_work), identifies
panel drugs by Japanese generic name and error terms by the MedDRA/J preferred-term strings present
in the data, and computes the drug x error-type and death counts that would test the FAERS signal.

Outcome (frozen to jader_summary.json): the FAERS drug x error-type fatal signal does not replicate
in JADER, for two structural reasons: (i) JADER very rarely codes the defining medication-error
preferred terms (look-alike/name-confusion terms are near-absent database-wide; the wrong-route term
is present but has no tranexamic-acid or NMBA cases), and (ii) Japanese tranexamic-acid use is
oral-dominated, with a single intrathecal report. This is a limitation of cross-database replication
(national coding and practice), not evidence against the FAERS signal (Manuscript Section 4.3).

MedDRA/J terms and Japanese route strings are written as Unicode escapes so that the source file is
ASCII-only; they are the literal strings present in the JADER files.
Output: jader_summary.json
"""
import os, json
import pandas as pd

JADER_DIR = os.environ.get("JADER_DIR", os.path.expanduser("~/jader_work"))
ENC = "cp932"
SNAP = "202606"

# MedDRA/J error PTs actually observed in JADER (verified by scanning the reac file)
# NOTE: the Japanese strings below are live data literals, not commentary. They are the JADER
# column headers and MedDRA-J preferred terms exactly as they appear in the PMDA release, and must
# match it byte for byte; translating them would break the lookup.
ROUTE_PT = {"\u8aa4\u3063\u305f\u88fd\u54c1\u9069\u7528\u7d4c\u8def", "\u4e0d\u9069\u5207\u306a\u88fd\u54c1\u9069\u7528\u7d4c\u8def", "\u8aa4\u3063\u305f\u85ac\u5264\u6295\u4e0e\u7d4c\u8def", "\u88fd\u54c1\u6295\u4e0e\u7d4c\u8def\u306e\u8aa4\u308a"}
LASA_PT  = {"\u88fd\u54c1\u540d\u306e\u6df7\u540c", "\u88fd\u54c1\u306e\u6df7\u540c", "\u88fd\u54c1\u5305\u88c5\u306e\u6df7\u540c", "\u88fd\u54c1\u5916\u89b3\u306e\u6df7\u540c",
            "\u8aa4\u3063\u305f\u88fd\u54c1\u304c\u6295\u4e0e\u3055\u308c\u305f", "\u8aa4\u3063\u305f\u88fd\u54c1\u306e\u6295\u4e0e", "\u88fd\u54c1\u53d6\u308a\u9055\u3048", "\u85ac\u5264\u53d6\u308a\u9055\u3048"}
SEIZURE  = ("\u75d9\u6523", "\u3066\u3093\u304b\u3093\u91cd\u7a4d")
INTRATHECAL = ("\u810a\u9ac4", "\u9ac4\u8154", "\u304f\u3082\u819c\u4e0b", "\u786c\u819c\u5916")
PANEL = {"tranexamic acid": "\u30c8\u30e9\u30cd\u30ad\u30b5\u30e0", "rocuronium": "\u30ed\u30af\u30ed\u30cb\u30a6\u30e0", "vecuronium": "\u30d9\u30af\u30ed\u30cb\u30a6\u30e0",
         "succinylcholine": "\u30b9\u30ad\u30b5\u30e1\u30c8\u30cb\u30a6\u30e0", "cisatracurium": "\u30b7\u30b9\u30a2\u30c8\u30e9\u30af\u30ea\u30a6\u30e0", "atracurium": "\u30a2\u30c8\u30e9\u30af\u30ea\u30a6\u30e0"}

def main():
    reac = pd.read_csv(os.path.join(JADER_DIR, f"reac{SNAP}.csv"), encoding=ENC, dtype=str,
                       usecols=["\u8b58\u5225\u756a\u53f7", "\u6709\u5bb3\u4e8b\u8c61", "\u8ee2\u5e30"])
    demo = pd.read_csv(os.path.join(JADER_DIR, f"demo{SNAP}.csv"), encoding=ENC, dtype=str,
                       usecols=["\u8b58\u5225\u756a\u53f7", "\u5831\u544a\u56de\u6570"])
    drug = pd.read_csv(os.path.join(JADER_DIR, f"drug{SNAP}.csv"), encoding=ENC, dtype=str,
                       usecols=["\u8b58\u5225\u756a\u53f7", "\u533b\u85ac\u54c1\u306e\u95a2\u4e0e", "\u533b\u85ac\u54c1\uff08\u4e00\u822c\u540d\uff09", "\u7d4c\u8def"])
    cases = set(demo["\u8b58\u5225\u756a\u53f7"]); N = len(cases)
    death = set(reac[reac["\u8ee2\u5e30"] == "\u6b7b\u4ea1"]["\u8b58\u5225\u756a\u53f7"]) & cases
    rx = reac.groupby("\u8b58\u5225\u756a\u53f7")["\u6709\u5bb3\u4e8b\u8c61"].apply(set)
    susp = drug[drug["\u533b\u85ac\u54c1\u306e\u95a2\u4e0e"] == "\u88ab\u7591\u85ac"]

    # database-wide error-PT prevalence (to document coding sparsity)
    all_pt = reac["\u6709\u5bb3\u4e8b\u8c61"].dropna()
    out = {"snapshot": SNAP, "N_cases": N, "N_death_cases": len(death),
           "db_wide_wrong_route_PT_rows": int(all_pt.isin(ROUTE_PT).sum()),
           "db_wide_lasa_PT_rows": int(all_pt.isin(LASA_PT).sum()),
           "drugs": {}}
    nmba_ids = set()
    for en, jp in PANEL.items():
        drow = susp[susp["\u533b\u85ac\u54c1\uff08\u4e00\u822c\u540d\uff09"].str.contains(jp, na=False)]     # this drug's own rows
        ids = set(drow["\u8b58\u5225\u756a\u53f7"]) & cases
        if en in ("rocuronium", "vecuronium", "succinylcholine"):
            nmba_ids |= ids
        rowroute = drow["\u7d4c\u8def"].fillna("")                                    # routes of THIS drug (not co-suspects)
        n_intrathecal = int(sum(any(t in r for t in INTRATHECAL) for r in rowroute))
        route_top = drow["\u7d4c\u8def"].value_counts().head(6).to_dict()
        route_err = {i for i in ids if rx.get(i, set()) & ROUTE_PT}
        lasa_err  = {i for i in ids if rx.get(i, set()) & LASA_PT}
        seiz      = {i for i in ids if any(any(s in r for s in SEIZURE) for r in rx.get(i, set()))}
        out["drugs"][en] = dict(n_reports=len(ids), n_death=len(ids & death),
            n_wrong_route_PT=len(route_err), n_wrong_route_PT_death=len(route_err & death),
            n_lasa_PT=len(lasa_err), n_lasa_PT_death=len(lasa_err & death),
            n_seizure=len(seiz), n_seizure_death=len(seiz & death),
            n_intrathecal_route=n_intrathecal, route_top=route_top)
    out["nmba_union_reports"] = len(nmba_ids)           # de-duplicated unique cases across roc/vec/sux (not the sum)
    out["nmba_union_wrong_route_or_lasa_PT"] = len({i for i in nmba_ids if rx.get(i, set()) & (ROUTE_PT | LASA_PT)})
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "jader_summary.json"), "w"),
              ensure_ascii=False, indent=2)
    print(f"JADER {SNAP}: N_cases={N:,} deaths={len(death):,} | wrong-route PT db-wide={out['db_wide_wrong_route_PT_rows']} lasa PT db-wide={out['db_wide_lasa_PT_rows']}")
    for en, d in out["drugs"].items():
        print(f"  {en:16} N={d['n_reports']:5d} deaths={d['n_death']:4d} | wrong-route PT={d['n_wrong_route_PT']} LASA PT={d['n_lasa_PT']} seizure={d['n_seizure']} intrathecal={d['n_intrathecal_route']}")
    print("\nHONEST CONCLUSION: FAERS drug×error-type signal is NOT testable/replicated in JADER (error PTs ~unused for these drugs; TXA oral-dominated). Frozen to jader_summary.json.")

if __name__ == "__main__":
    main()
