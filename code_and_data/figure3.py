#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 3 — Collider-free fatal signals (A), reporting CFR (B), covariate stability (C), and within-drug lethality (D)."""
import os, json
from decimal import Decimal, ROUND_HALF_UP
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from pubfig_style import WIDTH_170MM_IN, PALETTE, apply_style, despine, save_pubfig

DATA = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.abspath(os.path.join(DATA, "..", "Figures"))

dth = pd.read_csv(os.path.join(DATA, "death_signals_stage2.csv"))
lg  = pd.read_csv(os.path.join(DATA, "logistic_death_stage2.csv"))
mh  = pd.read_csv(os.path.join(DATA, "active_comparator_MH.csv"))
cal = json.load(open(os.path.join(DATA, "calibration_summary.json")))
surv_set = {(r["drug"], r["error_cat"]) for r in cal["credible_calibrated"] if r["survives"]}

lg = lg.merge(dth[["drug", "error_cat", "signal_death"]], on=["drug", "error_cat"], how="left")
lg["signal_death"] = lg["signal_death"].fillna(0).astype(int)

CATSHORT = {"RouteError": "route", "LASA": "LASA", "DoseError": "dosing", "TimingOther": "timing"}
DRUGSHORT = {"tranexamic acid": "TXA", "norepinephrine": "norepi", "epinephrine": "epi"}
def clab(drug, cat):
    ds = DRUGSHORT.get(drug, drug)
    suf = " †" if drug == "fentanyl" else (" ‡" if drug == "epinephrine" else "")
    return f"{ds}·{CATSHORT.get(cat, cat)}{suf}"

apply_style(7.0)
fig = plt.figure(figsize=(WIDTH_170MM_IN, 5.95))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.18, 0.95], width_ratios=[1.10, 1.0],
              left=0.175, right=0.980, top=0.945, bottom=0.075, hspace=0.38, wspace=0.46)

# ---- Panel A: 3-tier fatal signal ROR_death forest ----
axa = fig.add_subplot(gs[0, 0])
d = dth[dth.signal_death == 1].copy().sort_values("ROR_death", ascending=True).reset_index(drop=True)
y = np.arange(len(d))
for yi, r in enumerate(d.itertuples()):
    if r.drug == "fentanyl":
        col, mfc, ec = PALETTE["grey"], PALETTE["grey"], PALETTE["grey"]
    elif (r.drug, r.error_cat) in surv_set:
        col, mfc, ec = PALETTE["vermil"], PALETTE["vermil"], PALETTE["vermil"]
    else:
        col, mfc, ec = PALETTE["amber"], "white", PALETTE["amber"]
    axa.errorbar(r.ROR_death, yi, xerr=[[r.ROR_death - r.ROR_death_lo], [r.ROR_death_hi - r.ROR_death]],
                 fmt="s", color=col, mfc=mfc, mec=col, mew=1.0, ecolor=ec, elinewidth=1.0, capsize=1.8, ms=3.8, zorder=3)
    qfmt = Decimal("1") if r.ROR_death >= 20 else Decimal("0.1")
    vtxt = str(Decimal(str(round(float(r.ROR_death), 2))).quantize(qfmt, rounding=ROUND_HALF_UP))
    axa.text(2800, yi, vtxt, ha="right", va="center", fontsize=6.45,
             fontweight="bold" if (r.drug, r.error_cat) in surv_set else "normal",
             color=col)

axa.axvline(1, ls="--", lw=0.85, color=PALETTE["grey"])
axa.set_xscale("log")
axa.set_xlim(0.85, 3400)
axa.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axa.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axa.set_yticks(y)
axa.set_yticklabels([f"{clab(r.drug, r.error_cat)} (d={int(r.n_death)})" for r in d.itertuples()], fontsize=6.5)
axa.set_xlabel("Death vs non-death ROR (95% CI)", fontsize=7.0)
axa.set_title("Fatal disproportionality (13 signals)", fontsize=7.8, color=PALETTE["vermil"], pad=5)
axa.legend(handles=[
    Line2D([0], [0], marker="s", ls="", mfc=PALETTE["vermil"], mec=PALETTE["vermil"], ms=4, label="Calibrated (8/11, q<0.05)"),
    Line2D([0], [0], marker="s", ls="", mfc="white", mec=PALETTE["amber"], mew=1.0, ms=4, label="Uncalibrated / epi ‡ (3)"),
    Line2D([0], [0], marker="s", ls="", mfc=PALETTE["grey"], mec=PALETTE["grey"], ms=4, label="Opioid set-aside † (2)"),
], loc="lower left", bbox_to_anchor=(0.20, 0.00), fontsize=6.45, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", handletextpad=0.28, borderpad=0.15, labelspacing=0.18)
despine(axa)
axa.text(-0.37, 1.10, "A", transform=axa.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel B: Reporting case-fatality (n >= 10) ----
axb = fig.add_subplot(gs[0, 1])
c = dth[dth.n_reports >= 10].sort_values("reporting_case_fatality", ascending=True).tail(11).reset_index(drop=True)
yb = np.arange(len(c))
colsb = [PALETTE["grey"] if r.drug == "fentanyl" else PALETTE["sky"] for r in c.itertuples()]
axb.barh(yb, c.reporting_case_fatality * 100, color=colsb, height=0.68, zorder=3)
for yi, v in enumerate(c.reporting_case_fatality):
    axb.text(v * 100 + 1.5, yi, f"{v*100:.0f}%", va="center", fontsize=6.5, color=PALETTE["ink"])
axb.set_yticks(yb)
axb.set_yticklabels([clab(r.drug, r.error_cat) for r in c.itertuples()], fontsize=6.5)
axb.set_xlim(0, 100)
axb.set_xlabel("Reporting case-fatality (%)", fontsize=7.0)
axb.set_title("Reporting case-fatality (≥10 reports)", fontsize=7.8, pad=5)
despine(axb)
axb.text(-0.34, 1.10, "B", transform=axb.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel C: Crude vs Adjusted OR ----
axc = fig.add_subplot(gs[1, 0])
m = lg.dropna(subset=["adj_OR", "crude_ROR_death"]).copy()
lim = (0.85, 500)
axc.plot(lim, lim, ls="--", lw=0.8, color=PALETTE["grey"])
for sflag, col, lab in [(0, PALETTE["grey"], "Non-signal"), (1, PALETTE["vermil"], "BH fatal signal")]:
    sub = m[(m.signal_death == sflag) & (m.drug != "fentanyl")]
    axc.scatter(sub.crude_ROR_death.clip(*lim), sub.adj_OR.clip(*lim), s=20, c=col,
                alpha=0.85, edgecolor="white", linewidth=0.35, label=lab, zorder=3)
subf = m[m.drug == "fentanyl"]
axc.scatter(subf.crude_ROR_death.clip(*lim), subf.adj_OR.clip(*lim), s=24, marker="^",
            c=PALETTE["slate"], edgecolor="white", linewidth=0.35, label="Fentanyl † (set aside)", zorder=4)
axc.set_xscale("log"); axc.set_yscale("log")
axc.set_xlim(*lim); axc.set_ylim(*lim)
axc.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axc.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axc.yaxis.set_major_locator(FixedLocator([1, 10, 100]))
axc.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axc.set_xlabel("Crude death ROR", fontsize=7.0)
axc.set_ylabel("Adjusted OR (age, sex, yr)", fontsize=7.0)
axc.legend(loc="upper left", fontsize=6.45, handletextpad=0.3, labelspacing=0.22)
axc.set_title("Demographic & temporal adjustment", fontsize=7.8, pad=5)
despine(axc)
axc.text(-0.37, 1.12, "C", transform=axc.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel D (NEW): Drug-held-constant active-comparator incremental lethality ----
axd = fig.add_subplot(gs[1, 1])
cat_ord = ["TimingOther", "DoseError", "RouteError", "LASA"]
cat_names = {"LASA": "LASA /\nwrong drug", "RouteError": "Wrong\nroute", "DoseError": "Dosing\nerror", "TimingOther": "Timing /\nother"}
mh_idx = mh.set_index("error_cat").reindex(cat_ord)
yd = np.arange(len(cat_ord))

for i, cat in enumerate(cat_ord):
    r = mh_idx.loc[cat]
    # All drugs (including fentanyl) — upper offset
    axd.errorbar(r.MH_OR_death, i + 0.16,
                 xerr=[[r.MH_OR_death - r.MH_OR_death_lo], [r.MH_OR_death_hi - r.MH_OR_death]],
                 fmt="o", mfc="white", mec=PALETTE["grey"], ecolor=PALETTE["grey"],
                 mew=0.95, elinewidth=0.9, capsize=1.8, ms=3.8, zorder=3)
    # Fentanyl excluded — lower offset
    is_sig = (r.MH_OR_death_no_fentanyl_lo > 1.0)
    col2 = PALETTE["vermil"] if is_sig else PALETTE["blue"]
    axd.errorbar(r.MH_OR_death_no_fentanyl, i - 0.16,
                 xerr=[[r.MH_OR_death_no_fentanyl - r.MH_OR_death_no_fentanyl_lo],
                       [r.MH_OR_death_no_fentanyl_hi - r.MH_OR_death_no_fentanyl]],
                 fmt="o", mfc=col2, mec=col2, ecolor=col2,
                 elinewidth=1.15, capsize=1.8, ms=4.2, zorder=4)
    star = "*" if is_sig else ""
    if cat == "RouteError":
        axd.text(11.8, i + 0.18, f"({r.MH_OR_death:.2f})", ha="right", va="center", fontsize=6.45, color=PALETTE["grey"])
    axd.text(11.8, i - 0.16, f"{r.MH_OR_death_no_fentanyl:.2f}{star}", ha="right", va="center",
             fontsize=6.45, fontweight="bold" if is_sig else "normal", color=col2)

axd.axvline(1, ls="--", lw=0.85, color=PALETTE["grey"])
axd.set_xscale("log")
axd.set_xlim(0.40, 13.2)
axd.xaxis.set_major_locator(FixedLocator([0.5, 1, 2, 4]))
axd.xaxis.set_major_formatter(FixedFormatter(["0.5", "1", "2", "4"]))
axd.xaxis.set_minor_formatter(NullFormatter())
axd.set_yticks(yd)
axd.set_yticklabels([cat_names[c] for c in cat_ord], fontsize=6.55)
axd.set_xlabel("Within-drug MH death OR (95% CI)", fontsize=7.0)
axd.set_title("Within-drug lethality (drug held constant)", fontsize=7.8, color=PALETTE["blue"], pad=5)
axd.legend(handles=[
    Line2D([0], [0], marker="o", ls="", mfc="white", mec=PALETTE["grey"], ms=4, label="All 26 drugs"),
    Line2D([0], [0], marker="o", ls="", mfc=PALETTE["vermil"], mec=PALETTE["vermil"], ms=4, label="No fentanyl (95% CI>1*)"),
    Line2D([0], [0], marker="o", ls="", mfc=PALETTE["blue"], mec=PALETTE["blue"], ms=4, label="No fentanyl (NS)"),
], loc="lower left", bbox_to_anchor=(0.24, 0.00), fontsize=6.45, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", handletextpad=0.25, borderpad=0.12, labelspacing=0.18)
despine(axd)
axd.text(-0.34, 1.12, "D", transform=axd.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

save_pubfig(fig, "Figure3", OUT_DIR)
print("Saved Figure 3 v2")
