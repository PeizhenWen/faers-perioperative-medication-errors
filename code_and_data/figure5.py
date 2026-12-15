#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5 — External triangulation (A), post-NRFit persistence (B), interception gap (C), and triplicate blinded cohort audit (D)."""
import os, json
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from pubfig_style import WIDTH_170MM_IN, PALETTE, apply_style, despine, save_pubfig

DATA = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.abspath(os.path.join(DATA, "..", "Figures"))

elev = json.load(open(os.path.join(DATA, "elevation_summary.json")))
txa_up = json.load(open(os.path.join(DATA, "txa_literature_update.json")))
cv_val = json.load(open(os.path.join(DATA, "cohort_validation_clinician.json")))
tnf = pd.read_csv(os.path.join(DATA, "temporal_nrfit.csv"))

L1 = elev["lever1_faers_triangulation"]
L4 = elev["lever4"]

apply_style(7.0)
fig = plt.figure(figsize=(WIDTH_170MM_IN, 5.75))
gs = GridSpec(2, 2, figure=fig, height_ratios=[0.96, 1.08], width_ratios=[1.0, 1.05],
              left=0.165, right=0.980, top=0.945, bottom=0.075, hspace=0.40, wspace=0.46)

# ---- Panel A: External triangulation (FAERS + Patel 2023 + 2023-2026 update) ----
axa = fig.add_subplot(gs[0, 0])
x = np.arange(2); w = 0.36
faers_tot = [L1["txa_neuraxial_any_n"], L1["txa_neuraxial_any_death"]]  # 101, 23
patel_base = [txa_up["patel_baseline"]["cases"], txa_up["patel_baseline"]["deaths"]]  # 22, 8
add_post = [txa_up["tally"]["n_additional"], txa_up["tally"]["n_deaths"]]  # +5, +1

axa.bar(x - w/2, faers_tot, w, color=PALETTE["blue"], label="FAERS neuraxial TXA", zorder=3)
axa.bar(x + w/2, patel_base, w, color=PALETTE["orange"], label="Patel 2023 review", zorder=3)
axa.bar(x + w/2, add_post, w, bottom=patel_base, color=PALETTE["vermil"], label="+2023–26 cases", zorder=3)

for xi, v in zip(x - w/2, faers_tot):
    axa.text(xi, v + 2.0, str(v), ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=PALETTE["blue"])
for xi, b0, b1 in zip(x + w/2, patel_base, add_post):
    axa.text(xi, b0 + b1 + 2.0, f"{b0+b1}", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=PALETTE["vermil"])

axa.set_xticks(x); axa.set_xticklabels(["Reports / cases", "Deaths"], fontsize=6.8)
axa.set_ylabel("Documented count", fontsize=7.0)
axa.set_ylim(0, 128)
axa.text(0.98, 0.56, "~5 intrathecal events/yr\nin both streams;\nalso in Canada Vigilance",
         transform=axa.transAxes, ha="right", va="top", fontsize=6.45, color=PALETTE["slate"])
axa.legend(loc="upper right", fontsize=6.45, handlelength=1.1, handletextpad=0.3, labelspacing=0.2)
axa.set_title("External triangulation (neuraxial TXA)", fontsize=7.8, color=PALETTE["vermil"], pad=5)
despine(axa)
axa.text(-0.34, 1.12, "A", transform=axa.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel B: Temporal persistence across ISO 80369-6 (NRFit) rollout ----
axb = fig.add_subplot(gs[0, 1])
txr = tnf[tnf.signal == "TXA·route"].set_index("year").reindex(range(2013, 2026)).fillna(0)
yrs = txr.index.values
axb.set_ylim(0, 32)
axb.axvspan(2015.5, 2020.5, color=PALETTE["sky"], alpha=0.20, zorder=0)
axb.text(2018.1, 24.5, "NRFit rollout\n(ISO 80369-6)", ha="center", va="top", fontsize=6.45, fontweight="bold", color=PALETTE["blue"])
axb.bar(yrs, txr.n_reports.values, color=PALETTE["blue"], zorder=3, label="Total reports")
axb.bar(yrs, txr.n_death.values, color=PALETTE["vermil"], zorder=4, label="Fatal reports")
axb.set_xticks([2013, 2016, 2019, 2022, 2025])
axb.set_xlabel("FDA receipt year", fontsize=7.0)
axb.set_ylabel("Wrong-route TXA (n)", fontsize=7.0)
p_counts = " → ".join(str(p["n"]) for p in elev["lever3_txa_route_by_period"])
axb.text(0.03, 0.58, f"{p_counts} reports\n(3 → 0 → 10 deaths)\nNo post-rollout decline",
         transform=axb.transAxes, ha="left", va="top", fontsize=6.45, color=PALETTE["slate"])
axb.legend(loc="upper left", fontsize=6.45, handlelength=1.1, handletextpad=0.3, labelspacing=0.2)
axb.set_title("Persistence across NRFit rollout", fontsize=7.8, pad=5)
despine(axb)
axb.text(-0.30, 1.12, "B", transform=axb.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel C: Downstream interception failure ----
axc = fig.add_subplot(gs[1, 0])
n_d = L4["danger_n"]; inter = L4["danger_intercepted"]; dth_n = L4["danger_death"]; nonf = n_d - inter - dth_n
cats = ["Reached patient,\nfatal", "Reached patient,\nnon-fatal", "Intercepted\n(near-miss)"]
vals = [dth_n, nonf, inter]
cols = [PALETTE["vermil"], PALETTE["sky"], PALETTE["green"]]
yc = np.arange(3)
axc.barh(yc, vals, color=cols, height=0.58, zorder=3)
for yi, v in zip(yc, vals):
    axc.text(v + 18, yi, f"{v} ({100*v/n_d:.1f}%)", va="center", fontsize=6.5, fontweight="bold" if yi == 0 else "normal", color=PALETTE["ink"])
axc.set_yticks(yc); axc.set_yticklabels(cats, fontsize=6.5)
axc.set_xlim(0, 1380)
axc.set_xlabel(f"Reports (of {n_d:,} route/LASA errors)", fontsize=7.0)
axc.set_title("Near-zero downstream interception", fontsize=7.8, pad=5)
despine(axc)
axc.text(-0.34, 1.10, "C", transform=axc.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel D (NEW): Triplicate blinded cohort audit (n = 200) ----
axd = fig.add_subplot(gs[1, 1])
strata = [
    ("Epinephrine ‡ (n=63)", cv_val["by_drug"]["epinephrine"], True),
    ("Fentanyl † (n=17)", cv_val["by_drug"]["fentanyl"], True),
    ("All cohort (n=150)", cv_val["arm_A_algorithm_positive"], False),
    ("No epinephrine (n=87)", cv_val["excluding_epinephrine"], False),
    ("Priority drugs (n=56)", cv_val["table1_priority_drugs"], False),
    ("Core 7 drugs (n=53)", cv_val["headline_seven_drugs"], False),
]
yd = np.arange(len(strata))
for i, (slab, st, is_setaside) in enumerate(strata):
    p_cons = st["PPV_conservative"][0]
    p_det, lo_det, hi_det = st["PPV_determinate"]
    bar_col = "#CBD5E1" if is_setaside else "#BAE6FD"
    pt_col  = PALETTE["grey"] if is_setaside else (PALETTE["teal"] if i >= 4 else PALETTE["blue"])
    axd.barh(i, p_cons, color=bar_col, height=0.62, zorder=2)
    axd.errorbar(p_det, i, xerr=[[p_det - lo_det], [hi_det - p_det]],
                 fmt="D", mfc=pt_col, mec=pt_col, ecolor=pt_col, elinewidth=1.05, capsize=1.8, ms=3.8, zorder=4)
    axd.text(103.5, i, f"{p_det:.1f}%", ha="left", va="center", fontsize=6.45,
             fontweight="bold" if i >= 4 else "normal", color=pt_col)

axd.set_yticks(yd)
axd.set_yticklabels([s[0] for s in strata], fontsize=6.45)
axd.set_xlim(0, 127)
axd.set_xticks([0, 25, 50, 75, 100])
axd.set_xlabel("Validated cohort PPV (%)", fontsize=7.0)
axd.set_title("Triplicate blinded cohort audit (κ = 0.76)", fontsize=7.8, color=PALETTE["teal"], pad=5)
axd.legend(handles=[
    Patch(fc="#BAE6FD", label="Conservative PPV"),
    Line2D([0], [0], marker="D", ls="", mfc=PALETTE["teal"], mec=PALETTE["teal"], ms=3.8, label="Determinate (95% CI)"),
], loc="lower right", bbox_to_anchor=(0.81, 0.00), fontsize=6.45, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", handlelength=1.0, handletextpad=0.3, labelspacing=0.18)
despine(axd)
axd.text(-0.30, 1.10, "D", transform=axd.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

save_pubfig(fig, "Figure5", OUT_DIR)
print("Saved Figure 5 v2")
