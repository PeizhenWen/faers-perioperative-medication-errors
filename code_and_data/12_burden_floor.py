#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""12_burden_floor.py — a defensible LOWER BOUND on the burden of intrathecal/neuraxial tranexamic-acid
catastrophes, triangulated from two independent capture systems.

FAERS has no denominator, so a point incidence is impossible and we do not attempt one (that would require
an unknowable reporting fraction). What IS defensible is a FLOOR: the count of *documented* events per year,
which is necessarily an under-count but is real. We compute two independent floors and show they converge.

  (a) FAERS floor  : explicit intrathecal wrong-route tranexamic-acid reports over the study window
                     (2012Q4 -> latest quarter). From frozen elevation_summary.json / death_signals.
  (b) Literature floor: Patel 2023 (Eur J Anaesthesiol; PubMed PMID 36877159, DOI 10.1097/EJA.0000000000001812)
                     — 22 accidental intrathecal-TXA errors, 8 deaths (36%), Jul 2018 - Sep 2022 (a ~4.2-yr window).

Both are spontaneous/published under-counts, so each is a lower bound; their convergence at ~5 documented
events/year is the bounded-below burden statement. No denominator is assumed and no point estimate is made.

Output: burden_floor.json (Manuscript Section 3.7; run_all_checks.py)."""
import os, json

HERE = os.path.dirname(os.path.abspath(__file__))

# --- study window (matches Methods 2.1: FAERS 2012Q4 .. latest quarter at extraction) ---
FAERS_YEARS = 2026.25 - 2012.75          # 2012Q4 -> 2026Q1 boundary, in years = 13.5

def main():
    elev = json.load(open(os.path.join(HERE, "elevation_summary.json")))
    tri = elev["lever1_faers_triangulation"]
    intrathecal_n = int(tri["txa_route_intrathecal_explicit"])   # 64 explicit-intrathecal wrong-route TXA
    route_n = int(tri["txa_route_n"]); route_death = int(tri["txa_route_death"])  # 79 / 13
    neur_n = int(tri["txa_route_neuraxial_n"]); neur_death = int(tri["txa_route_neuraxial_death"])  # 68 / 12

    faers_intrathecal_per_yr = intrathecal_n / FAERS_YEARS
    faers_route_per_yr = route_n / FAERS_YEARS
    faers_death_per_yr = route_death / FAERS_YEARS

    # Patel 2023 literature floor (PubMed-verified counts; window Jul 2018 - Sep 2022)
    pat_n, pat_death, pat_years = 22, 8, (2022 + 9/12) - (2018 + 7/12)   # 4.1667 yr
    pat_per_yr = pat_n / pat_years
    pat_death_per_yr = pat_death / pat_years

    out = {
        "faers_floor": {
            "intrathecal_explicit_reports": intrathecal_n,
            "wrong_route_reports": route_n, "wrong_route_deaths": route_death,
            "neuraxial_reports": neur_n, "neuraxial_deaths": neur_death,
            "window_years": round(FAERS_YEARS, 1),
            "intrathecal_per_year": round(faers_intrathecal_per_yr, 1),
            "wrong_route_per_year": round(faers_route_per_yr, 1),
            "deaths_per_year": round(faers_death_per_yr, 1),
        },
        "literature_floor": {
            "source": "Patel 2023, Eur J Anaesthesiol (PMID 36877159, DOI 10.1097/EJA.0000000000001812)",
            "intrathecal_errors": pat_n, "deaths": pat_death, "fatal_pct": round(100*pat_death/pat_n, 0),
            "window_years": round(pat_years, 1),
            "errors_per_year": round(pat_per_yr, 1), "deaths_per_year": round(pat_death_per_yr, 1),
        },
        "convergence": {
            "documented_events_per_year_floor": round((faers_intrathecal_per_yr + pat_per_yr) / 2, 1),
            "statement": ("Two independent capture systems (US-anchored FAERS and the international published "
                          "literature) each document ~5 accidental intrathecal/neuraxial tranexamic-acid errors "
                          "per year. Because both under-capture, this is a LOWER BOUND on the true burden, not an "
                          "incidence; the true rate cannot be point-estimated from spontaneous data. Even this "
                          "floor is unacceptable for a 100%-preventable wrong-route never-event with >50% "
                          "death-or-permanent-harm."),
        },
    }
    json.dump(out, open(os.path.join(HERE, "burden_floor.json"), "w"), ensure_ascii=False, indent=2)

    f = out["faers_floor"]; l = out["literature_floor"]; c = out["convergence"]
    print("BOUNDED-BELOW BURDEN (documented floor, not incidence)")
    print(f"  FAERS      : {f['intrathecal_explicit_reports']} explicit-intrathecal wrong-route TXA reports / "
          f"{f['window_years']} yr = {f['intrathecal_per_year']}/yr "
          f"({f['wrong_route_reports']} wrong-route, {f['wrong_route_deaths']} deaths -> {f['deaths_per_year']} deaths/yr)")
    print(f"  Literature : {l['intrathecal_errors']} intrathecal errors, {l['deaths']} deaths ({l['fatal_pct']:.0f}%) / "
          f"{l['window_years']} yr = {l['errors_per_year']}/yr ({l['deaths_per_year']} deaths/yr)  [Patel 2023]")
    print(f"  Convergence: ~{c['documented_events_per_year_floor']} documented events/yr (LOWER BOUND).")

if __name__ == "__main__":
    main()
