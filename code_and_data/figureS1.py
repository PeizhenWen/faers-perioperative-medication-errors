#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Supplementary Figure S1 — Multi-axis de-confounding (A–C), multiverse vibration (D), and E-values (E) at 170 mm scale."""
import os
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter
from pubfig_style import WIDTH_170MM_IN, PALETTE, apply_style, despine, save_pubfig

DATA = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.abspath(os.path.join(DATA, "..", "Figures"))

P  = pd.read_csv(os.path.join(DATA, "provenance_strata.csv"))
I  = pd.read_csv(os.path.join(DATA, "indication_profile.csv"))
G  = pd.read_csv(os.path.join(DATA, "cumulative_disproportionality.csv"))
V  = pd.read_csv(os.path.join(DATA, "vibration_effects.csv"))
EV = pd.read_csv(os.path.join(DATA, "evalues.csv"))

CATSHORT = {"RouteError": "route", "LASA": "LASA", "DoseError": "dosing", "TimingOther": "timing"}
DSHORT = {"tranexamic acid": "TXA", "norepinephrine": "norepi", "epinephrine": "epi"}
def clab(dr, ct): return f"{DSHORT.get(dr, dr)}·{CATSHORT.get(ct, ct)}"

apply_style(7.0)
fig = plt.figure(figsize=(WIDTH_170MM_IN, 6.15))
gs_top = GridSpec(1, 3, figure=fig, left=0.145, right=0.985, top=0.945, bottom=0.560, wspace=0.54)
gs_bot = GridSpec(1, 2, figure=fig, left=0.175, right=0.985, top=0.435, bottom=0.075, wspace=0.48)

axa = fig.add_subplot(gs_top[0, 0])
axb = fig.add_subplot(gs_top[0, 1])
axc = fig.add_subplot(gs_top[0, 2])
axd = fig.add_subplot(gs_bot[0, 0])
axe = fig.add_subplot(gs_bot[0, 1])

# ---- Panel A: Provenance strata ----
order = ["US", "exUS", "HCP", "nonHCP"]
slab = {"US": "US", "exUS": "ex-US", "HCP": "HCP", "nonHCP": "non-HCP"}
rows = []
for dr, col in [("fentanyl", PALETTE["vermil"]), ("tranexamic acid", PALETTE["blue"])]:
    sub = P[(P.drug == dr) & (P.error_cat == "RouteError")].set_index("stratum")
    for st in order:
        if st in sub.index:
            rows.append((f"{DSHORT.get(dr, dr)}·{slab[st]}", sub.loc[st, "ROR_death"], sub.loc[st, "lo"], sub.loc[st, "hi"], col))
yv = np.arange(len(rows))[::-1]
for yi, (labi, r, lo, hi, col) in zip(yv, rows):
    axa.plot([lo, hi], [yi, yi], color=col, lw=1.2, zorder=2)
    axa.plot(r, yi, "s", color=col, ms=3.8, zorder=3)
    axa.text(3900, yi, f"{r:.0f}" if r>=15 else f"{r:.1f}", ha="right", va="center", fontsize=6.45, color=col)
axa.set_yticks(yv); axa.set_yticklabels([r[0] for r in rows], fontsize=6.45)
axa.set_xscale("log"); axa.set_xlim(0.7, 4600)
axa.xaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
axa.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100", "1k"]))
axa.axvline(1, ls="--", lw=0.8, color=PALETTE["grey"])
axa.set_xlabel("Fatal ROR (95% CI)", fontsize=6.9)
axa.set_title("Provenance collapse", fontsize=7.6, pad=5)
despine(axa)
axa.text(-0.48, 1.13, "A", transform=axa.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel B: Surgical indication anchoring ----
d = I.copy()
d["lab"] = d.apply(lambda r: clab(r.drug, r.error_cat), axis=1)
d = d.sort_values("pct_perioperative_indication").reset_index(drop=True)
yb = np.arange(len(d))
colsb = [PALETTE["vermil"] if (r.drug == "fentanyl" and r.error_cat == "RouteError") else PALETTE["green"] for r in d.itertuples()]
axb.barh(yb, d.pct_perioperative_indication, color=colsb, height=0.65, zorder=3)
for i, v in enumerate(d.pct_perioperative_indication):
    axb.text(v + 1.2, i, f"{v:.1f}%", va="center", fontsize=6.45, color=PALETTE["ink"])
axb.set_yticks(yb); axb.set_yticklabels(d.lab, fontsize=6.45)
axb.set_xlim(0, 64)
axb.set_xlabel("Surgical indication (%)", fontsize=6.9)
axb.set_title("Indication anchoring", fontsize=7.6, pad=5)
despine(axb)
axb.text(-0.48, 1.13, "B", transform=axb.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel C: Cumulative ROR_death trajectory ----
STY = {
    ("fentanyl", "RouteError"): (PALETTE["vermil"], "fentanyl·route"),
    ("tranexamic acid", "RouteError"): (PALETTE["blue"], "TXA·route"),
    ("tranexamic acid", "LASA"): (PALETTE["sky"], "TXA·LASA"),
    ("vecuronium", "LASA"): (PALETTE["green"], "vecuronium·LASA"),
}
for (dd, cc), sub in G.groupby(["drug", "error_cat"]):
    if (dd, cc) not in STY: continue
    ss = sub.sort_values("through_year"); col, lgd = STY[(dd, cc)]
    axc.plot(ss.through_year, ss.cum_ROR_death, marker="o", ms=2.4, lw=1.3, color=col, label=lgd)
axc.axvspan(2017, 2019, color=PALETTE["orange"], alpha=0.16, zorder=0)
axc.text(2018, 390, "opioid\nsurge", fontsize=6.45, color=PALETTE["amber"], ha="center", va="top")
axc.set_yscale("log"); axc.set_ylim(0.8, 560)
axc.yaxis.set_major_locator(FixedLocator([1, 10, 100]))
axc.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axc.set_xticks([2014, 2018, 2022, 2025])
axc.axhline(1, ls="--", lw=0.8, color=PALETTE["grey"])
axc.set_xlabel("Through year", fontsize=6.9)
axc.set_ylabel("Cumulative fatal ROR", fontsize=6.9)
axc.legend(fontsize=6.45, loc="lower right", frameon=True, facecolor="white", framealpha=0.90, edgecolor="none", handlelength=1.1, labelspacing=0.16)
axc.set_title("Opioid-surge timing", fontsize=7.6, pad=5)
despine(axc)
axc.text(-0.38, 1.13, "C", transform=axc.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel D: Vibration of effects (32 specifications) ----
TARGETS = [
    ("tran_Rout", "TXA·route"),
    ("tran_LASA", "TXA·LASA"),
    ("rocu_LASA", "rocuronium·LASA"),
    ("vecu_LASA", "vecuronium·LASA"),
]
data = [V[f"{k}_ROR"].dropna().values for k, _ in TARGETS]
pos = np.arange(len(TARGETS))
bp = axd.boxplot(data, positions=pos, orientation="horizontal", widths=0.52, patch_artist=True, showfliers=False)
for b in bp["boxes"]: b.set(facecolor=PALETTE["sky"], edgecolor=PALETTE["blue"], alpha=0.72)
for m in bp["medians"]: m.set(color=PALETTE["vermil"], linewidth=1.4)
for i, (k, _) in enumerate(TARGETS):
    v = V[f"{k}_ROR"].dropna().values
    axd.scatter(v, np.full_like(v, i) + np.random.RandomState(i).uniform(-0.12, 0.12, len(v)),
                s=8, c=PALETTE["blue"], alpha=0.55, zorder=3)
axd.axvline(1, ls="--", lw=0.85, color=PALETTE["grey"])
axd.set_xscale("log"); axd.set_xlim(0.8, 200)
axd.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axd.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axd.set_yticks(pos); axd.set_yticklabels([lb for _, lb in TARGETS], fontsize=6.5)
axd.set_xlabel("ROR across 32 specifications (100% retained)", fontsize=6.9)
axd.set_title("Multiverse vibration of effects", fontsize=7.6, pad=5)
despine(axd)
axd.text(-0.36, 1.12, "D", transform=axd.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel E: VanderWeele E-values ----
e = EV.dropna(subset=["E_value_point"]).copy()
e = e[e.drug != "fentanyl"].sort_values("E_value_point").reset_index(drop=True)
e["lab"] = e.apply(lambda r: clab(r.drug, r.error_cat) + (" ‡" if r.drug == "epinephrine" else ""), axis=1)
ye = np.arange(len(e))
axe.hlines(ye, e.E_value_CIlow.fillna(e.E_value_point), e.E_value_point, color=PALETTE["orange"], lw=2.0, zorder=2)
axe.scatter(e.E_value_point, ye, s=22, c=PALETTE["vermil"], zorder=3, label="Point estimate")
axe.scatter(e.E_value_CIlow, ye, s=18, c=PALETTE["blue"], marker="D", zorder=3, label="95% CI bound")
axe.axvline(2, ls=":", lw=0.8, color=PALETTE["grey"])
axe.set_yticks(ye); axe.set_yticklabels(e.lab, fontsize=6.45)
axe.set_xlabel("E-value (unmeasured confounder RR)", fontsize=6.9)
axe.legend(fontsize=6.45, loc="lower right", handletextpad=0.25, labelspacing=0.2)
axe.set_title("E-values for candidate fatal signals", fontsize=7.6, pad=5)
despine(axe)
axe.text(-0.36, 1.12, "E", transform=axe.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

save_pubfig(fig, "FigureS1", OUT_DIR)
print("Saved Figure S1 v2")
