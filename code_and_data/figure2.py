#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 2 — FAERS-wide error-type trajectories (2013–2025) and perioperative LASA disproportionality dominance."""
import os
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from pubfig_style import WIDTH_170MM_IN, PALETTE, SEQ_BLUE, apply_style, despine, save_pubfig

DATA = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.abspath(os.path.join(DATA, "..", "Figures"))

tr = pd.read_csv(os.path.join(DATA, "trends_stage2.csv"))
tr = tr[tr.year.astype(str).str.isdigit()].copy()
tr["year"] = tr["year"].astype(int)
tr = tr[(tr.year >= 2013) & (tr.year <= 2025)]  # All 13 complete calendar years (2013-2025)
s = pd.read_csv(os.path.join(DATA, "signals_stage2.csv"))

ORDER = ["LASA", "RouteError", "DoseError", "TimingOther"]
CATLAB = {"RouteError": "Wrong route", "LASA": "LASA / wrong drug", "DoseError": "Dosing", "TimingOther": "Timing / other"}
CATCOL = {"RouteError": PALETTE["blue"], "LASA": PALETTE["vermil"], "DoseError": PALETTE["green"], "TimingOther": PALETTE["orange"]}
HCAT = {"RouteError": "Wrong\nroute", "LASA": "LASA /\nwrong drug", "DoseError": "Dosing", "TimingOther": "Timing /\nother"}
CLASS_ORDER = ["NMBA", "LocalAnesthetic", "InhaledAnesthetic", "IVAnesthetic", "Reversal", "Vasoactive", "Opioid", "OtherHighAlert"]
CLASS_SHORT = {
    "NMBA": "NMBA", "LocalAnesthetic": "Local", "InhaledAnesthetic": "Inhal.",
    "IVAnesthetic": "IV", "Reversal": "Rev.", "Vasoactive": "Vaso.",
    "Opioid": "Opioid", "OtherHighAlert": "Other"
}

apply_style(7.0)
fig = plt.figure(figsize=(WIDTH_170MM_IN, 7.50))
gs = GridSpec(2, 2, figure=fig, height_ratios=[0.78, 2.38], width_ratios=[1.18, 1.0],
              left=0.145, right=0.980, top=0.955, bottom=0.055, hspace=0.28, wspace=0.52)

# ---- Panel A: log-scale per-100k rates (2013-2025) so all 4 trajectories are clearly separated ----
axa = fig.add_subplot(gs[0, 0])
for cat in ["DoseError", "TimingOther", "RouteError", "LASA"]:
    sub = tr[tr.error_cat == cat].sort_values("year")
    axa.plot(sub.year, sub.per100k, marker="o", ms=2.6, lw=1.45, color=CATCOL[cat], label=CATLAB[cat])
axa.set_yscale("log")
axa.set_ylim(72, 22000)
axa.yaxis.set_major_locator(FixedLocator([100, 300, 1000, 3000, 7000]))
axa.yaxis.set_major_formatter(FixedFormatter(["100", "300", "1,000", "3,000", "7,000"]))
axa.yaxis.set_minor_formatter(NullFormatter())
axa.set_xticks([2013, 2016, 2019, 2022, 2025])
axa.set_xlim(2012.6, 2025.4)
axa.set_xlabel("FDA receipt year", fontsize=7.1)
axa.set_ylabel("Reports / 100,000 (log)", fontsize=7.1)
axa.legend(fontsize=6.45, loc="upper left", ncol=2, columnspacing=0.7, handlelength=1.3, handletextpad=0.35)
despine(axa)
axa.set_title("Normalised error rates (FAERS-wide)", fontsize=7.8, pad=5)
axa.text(-0.27, 1.13, "A", transform=axa.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel B: absolute annual counts (in thousands, 2013-2025) ----
axb = fig.add_subplot(gs[0, 1])
piv = tr.pivot_table(index="year", columns="error_cat", values="n", aggfunc="sum").reindex(columns=ORDER).fillna(0) / 1000.0
axb.stackplot(piv.index, [piv[c].values for c in ORDER],
              colors=[CATCOL[c] for c in ORDER], labels=[CATLAB[c] for c in ORDER], alpha=0.90)
axb.set_xlim(2013, 2025)
axb.set_ylim(0, 118)
axb.set_xticks([2013, 2016, 2019, 2022, 2025])
axb.set_xlabel("FDA receipt year", fontsize=7.1)
axb.set_ylabel("Annual reports (×10³)", fontsize=7.1)
axb.legend(fontsize=6.45, loc="upper left", ncol=1, labelspacing=0.22, handlelength=1.1, handletextpad=0.35)
despine(axb)
axb.set_title("Annual error volume (FAERS-wide)", fontsize=7.8, pad=5)
axb.text(-0.28, 1.13, "B", transform=axb.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel C: 26 x 4 EBGM heatmap with class group tags ----
axc = fig.add_subplot(gs[1, 0])
pivh = s.pivot_table(index="drug", columns="error_cat", values="EBGM_gps", aggfunc="first").reindex(columns=ORDER)
sigp = s.pivot_table(index="drug", columns="error_cat", values="signal", aggfunc="first").reindex(columns=ORDER)
cls = s.groupby("drug")["drug_class"].first()
order = sorted(pivh.index, key=lambda d: (CLASS_ORDER.index(cls[d]), -pivh.loc[d, "LASA"] if not np.isnan(pivh.loc[d, "LASA"]) else 0))
pivh = pivh.reindex(order); sigp = sigp.reindex(order)

M = np.log10(pivh.values.astype(float).clip(0.3, 95))
cmap = LinearSegmentedColormap.from_list("seqb", SEQ_BLUE)
im = axc.imshow(M, cmap=cmap, aspect="auto", vmin=np.log10(0.3), vmax=np.log10(90))
axc.set_xticks(range(len(ORDER)))
axc.set_xticklabels([HCAT[c] for c in ORDER], fontsize=6.6)

def drug_ylab(d):
    if d == "fentanyl": return "fentanyl †"
    if d == "epinephrine": return "epinephrine ‡"
    return d

axc.set_yticks(range(len(order)))
axc.set_yticklabels([drug_ylab(d) for d in order], fontsize=6.5)

# Subtle white cell grid + values
for j in range(1, len(ORDER)):
    axc.axvline(j - 0.5, color="white", lw=0.6)
for i, d in enumerate(order):
    if i > 0:
        if cls[d] != cls[order[i-1]]:
            axc.axhline(i - 0.5, color=PALETTE["ink"], lw=0.85)
        else:
            axc.axhline(i - 0.5, color="white", lw=0.4)
    for j, c in enumerate(ORDER):
        v = pivh.loc[d, c]
        if not np.isnan(v):
            star = "*" if sigp.loc[d, c] == 1 else ""
            lbl = f"{v:.1f}{star}" if v < 10 else f"{v:.0f}{star}"
            axc.text(j, i, lbl, ha="center", va="center", fontsize=6.45,
                     fontweight="bold" if star else "normal",
                     color="white" if v >= 4.2 else PALETTE["ink"])

# Class brackets/tags on the right edge of y-labels (left outside axis)
start_i = 0
for i in range(len(order) + 1):
    if i == len(order) or (i > 0 and cls[order[i]] != cls[order[i-1]]):
        mid_y = (start_i + i - 1) / 2.0
        cname = CLASS_SHORT[cls[order[start_i]]]
        axc.text(3.60, mid_y, cname, ha="left", va="center", fontsize=6.45,
                 fontweight="bold", color=PALETTE["slate"])
        start_i = i

cb = fig.colorbar(im, ax=axc, orientation="horizontal", fraction=0.032, pad=0.075,
                  ticks=np.log10([0.3, 1, 3, 10, 30, 90]))
cb.ax.set_xticklabels(["0.3", "1", "3", "10", "30", "90"], fontsize=6.45)
cb.set_label("EBGM (Gamma–Poisson shrinkage; * signal rule)", fontsize=6.6, labelpad=2)
axc.set_title("EBGM across 26 drugs × 4 error types", fontsize=7.8, pad=5)
axc.text(-0.27, 1.035, "C", transform=axc.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel D: LASA ROR forest with aligned ROR point labels ----
axd = fig.add_subplot(gs[1, 1])
lasa = s[(s.error_cat == "LASA") & (s.a >= 3)].sort_values("ROR", ascending=True).reset_index(drop=True)
y = np.arange(len(lasa))
colors = [PALETTE["vermil"] if sig else PALETTE["grey"] for sig in lasa.signal]
axd.errorbar(lasa.ROR, y, xerr=[lasa.ROR - lasa.ROR_lo, lasa.ROR_hi - lasa.ROR],
             fmt="none", ecolor=PALETTE["grey"], elinewidth=0.95, capsize=1.8, zorder=2)
axd.scatter(lasa.ROR, y, c=colors, s=20, zorder=3, edgecolor="white", linewidth=0.35)
axd.axvline(1, ls="--", lw=0.85, color=PALETTE["grey"])
axd.set_xscale("log")
axd.set_xlim(0.25, 880)
axd.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axd.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))

for yi, r in enumerate(lasa.itertuples()):
    vtxt = f"{r.ROR:.0f}" if r.ROR >= 20 else f"{r.ROR:.1f}"
    axd.text(810, yi, vtxt, ha="right", va="center", fontsize=6.45,
             fontweight="bold" if r.signal else "normal",
             color=PALETTE["vermil"] if r.signal else PALETTE["grey"])

axd.set_ylim(-0.7, len(lasa) + 0.35)
axd.text(810, len(lasa) - 0.10, "ROR", ha="right", va="center", fontsize=6.45, fontweight="bold", color=PALETTE["slate"])
axd.set_yticks(y)
axd.set_yticklabels([drug_ylab(r.drug) for r in lasa.itertuples()], fontsize=6.5)
axd.set_xlabel("LASA reporting odds ratio (95% CI)", fontsize=7.1)
axd.set_title("LASA disproportionality (19/26 drugs)", fontsize=7.8, color=PALETTE["vermil"], pad=7)
despine(axd)
axd.text(-0.34, 1.035, "D", transform=axd.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

save_pubfig(fig, "Figure2", OUT_DIR)
print("Saved Figure 2 v2")
