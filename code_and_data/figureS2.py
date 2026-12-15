#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Supplementary Figure S2 — Empirical-null calibration (A, B), collider DAG (C), and reusable protocol (D) at 170 mm scale."""
import os, json
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Patch
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from pubfig_style import WIDTH_170MM_IN, PALETTE, apply_style, despine, save_pubfig

DATA = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.abspath(os.path.join(DATA, "..", "Figures"))

cal = json.load(open(os.path.join(DATA, "calibration_summary.json")))
dth = pd.read_csv(os.path.join(DATA, "death_signals_stage2.csv"))
dth["se"] = (np.log(dth.ROR_death_hi) - np.log(dth.ROR_death_lo)) / (2 * 1.96)
dth = dth[np.isfinite(dth.se) & (dth.se > 0)].copy()
dth["z"] = np.log(dth.ROR_death.clip(1e-3)) / dth.se
znull = dth[dth.drug != "fentanyl"].z.values
c0 = cal["rordeath_empirical_null"]["center"]
s0 = cal["rordeath_empirical_null"]["sd"]

DSHORT = {"tranexamic acid": "TXA", "norepinephrine": "norepi", "epinephrine": "epi"}
CATSHORT = {"RouteError": "route", "LASA": "LASA", "DoseError": "dosing"}

apply_style(7.0)
fig = plt.figure(figsize=(WIDTH_170MM_IN, 6.20))
gs_top = GridSpec(1, 2, figure=fig, width_ratios=[0.95, 1.15], left=0.105, right=0.982, top=0.945, bottom=0.555, wspace=0.44)
gs_bot = GridSpec(1, 2, figure=fig, width_ratios=[0.88, 1.22], left=0.025, right=0.985, top=0.455, bottom=0.025, wspace=0.10)

axa = fig.add_subplot(gs_top[0, 0])
axb = fig.add_subplot(gs_top[0, 1])
axc = fig.add_subplot(gs_bot[0, 0])
axd = fig.add_subplot(gs_bot[0, 1])

# ---- Panel A: Empirical null distribution ----
axa.hist(znull, bins=np.arange(-4, 9, 0.75), density=True, color=PALETTE["sky"], alpha=0.65,
         edgecolor="white", zorder=2, label=f"Observed z ({len(znull)} cells)")
xs = np.linspace(-4, 8.8, 300)
axa.plot(xs, stats.norm.pdf(xs, 0, 1), color=PALETTE["ink"], lw=1.35, ls="--", label="Theoretical N(0, 1)", zorder=3)
axa.plot(xs, stats.norm.pdf(xs, c0, s0), color=PALETTE["vermil"], lw=1.75, label=f"Empirical N({c0:.1f}, {s0:.1f})", zorder=4)
axa.axvline(0, color=PALETTE["grey"], lw=0.75)
axa.set_ylim(0, 0.48)
axa.set_xlabel("z = log(fatal ROR) / SE", fontsize=7.0)
axa.set_ylabel("Density", fontsize=7.0)
axa.legend(fontsize=6.45, loc="upper right", handlelength=1.2, labelspacing=0.2)
axa.set_title("Empirical-null calibration", fontsize=7.8, color=PALETTE["vermil"], pad=5)
despine(axa)
axa.text(-0.24, 1.12, "A", transform=axa.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel B: 8 of 11 candidate signals survive calibration ----
cc = cal["credible_calibrated"]
labs = [f"{DSHORT.get(r['drug'], r['drug'])}·{CATSHORT.get(r['error_cat'], r['error_cat'])}" + (" ‡" if r["drug"]=="epinephrine" else "") for r in cc]
ror = [r["ROR_death"] for r in cc]
cols = [PALETTE["vermil"] if r["survives"] else PALETTE["grey"] for r in cc]
yb = np.arange(len(cc))[::-1]
axb.barh(yb, ror, color=cols, height=0.66, zorder=3)
for yi, r in zip(yb, cc):
    axb.text(r["ROR_death"] * 1.06, yi, f"q={r['q_cal']:.3f}", va="center", fontsize=6.45,
             fontweight="bold" if r["survives"] else "normal",
             color=PALETTE["vermil"] if r["survives"] else PALETTE["grey"])
axb.set_yticks(yb); axb.set_yticklabels(labs, fontsize=6.5)
axb.set_xscale("log"); axb.set_xlim(1.5, 78)
axb.xaxis.set_major_locator(FixedLocator([2, 5, 10, 25, 50]))
axb.xaxis.set_major_formatter(FixedFormatter(["2", "5", "10", "25", "50"]))
axb.xaxis.set_minor_formatter(NullFormatter())
axb.set_xlabel("Fatal ROR (calibrated BH FDR)", fontsize=7.0)
axb.legend(handles=[
    Patch(fc=PALETTE["vermil"], label=f"Survives q<0.05 ({cal['n_survive']}/{cal['n_credible']})"),
    Patch(fc=PALETTE["grey"], label="Does not survive"),
], fontsize=6.45, loc="lower right", labelspacing=0.2)
axb.set_title("8 of 11 candidates survive calibration", fontsize=7.8, pad=5)
despine(axb)
axb.text(-0.30, 1.12, "B", transform=axb.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel C: Causal DAG ----
axc.set_xlim(0, 10); axc.set_ylim(0, 10.6); axc.axis("off")
axc.text(0.10, 10.55, "C", fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])
axc.text(0.85, 10.48, "Causal DAG of fatal signal bias", fontsize=7.8, fontweight="bold", va="top", color=PALETTE["ink"])

def dag_box(x, y, w, h, sym, sub, fc, ec, tc=None):
    axc.add_patch(FancyBboxPatch((x - w/2, y - h/2), w, h, boxstyle="round,pad=0.04,rounding_size=0.35",
                                 fc=fc, ec=ec, lw=1.0, zorder=3))
    axc.text(x, y + 0.34, sym, ha="center", va="center", fontsize=8.4, fontweight="bold", color=tc or PALETTE["ink"], zorder=4)
    axc.text(x, y - 0.24, sub, ha="center", va="center", fontsize=6.45, linespacing=1.08, color=tc or PALETTE["ink"], zorder=4)

dag_box(4.9, 8.65, 4.6, 1.50, "K", "Opioid / non-theatre\ncontamination", "#F1F5F9", PALETTE["ink"])
dag_box(1.82, 5.55, 3.35, 1.65, "E", "Drug × error-type\nexposure", "#DBEAFE", PALETTE["blue"])
dag_box(8.18, 5.55, 3.35, 1.65, "D", "Patient death\n(outcome)", "#FFEDD5", PALETTE["vermil"])
dag_box(4.9, 1.85, 4.8, 1.75, "R (Collider)", "Report submission &\nseverity selection", PALETTE["orange"], PALETTE["ink"], tc="white")

axc.add_patch(FancyArrowPatch((3.58, 5.55), (6.42, 5.55), arrowstyle="-|>", mutation_scale=10, lw=1.8, color=PALETTE["vermil"], zorder=2))
axc.text(5.00, 5.98, "Target effect", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=PALETTE["vermil"])

axc.add_patch(FancyArrowPatch((3.4, 7.90), (2.4, 6.45), arrowstyle="-|>", mutation_scale=9, lw=1.0, ls="--", color=PALETTE["slate"]))
axc.add_patch(FancyArrowPatch((6.4, 7.90), (7.4, 6.45), arrowstyle="-|>", mutation_scale=9, lw=1.0, ls="--", color=PALETTE["slate"]))
axc.add_patch(FancyArrowPatch((2.4, 4.68), (3.8, 2.80), arrowstyle="-|>", mutation_scale=9, lw=1.0, color=PALETTE["grey"]))
axc.add_patch(FancyArrowPatch((7.4, 4.68), (6.0, 2.80), arrowstyle="-|>", mutation_scale=9, lw=1.0, color=PALETTE["grey"]))
axc.text(4.9, 0.35, "Fatal-only subset conditions on R → collider bias",
         ha="center", va="center", fontsize=6.5, fontweight="bold", color=PALETTE["amber"])

# ---- Panel D: Reusable protocol table ----
axd.set_xlim(0, 10); axd.set_ylim(0, 10.6); axd.axis("off")
axd.text(0.05, 10.55, "D", fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])
axd.text(0.68, 10.48, "Reusable 7-step de-confounding protocol", fontsize=7.8, fontweight="bold", va="top", color=PALETTE["ink"])

protorows = [
    ("1. Collider (R)", "Death vs non-death inside error space", PALETTE["orange"]),
    ("2. Contamination (K)", "Indication filter + US/ex-US + surge check", PALETTE["blue"]),
    ("3. Death selection", "Non-fatal life-threatening ROR in survivors", PALETTE["green"]),
    ("4. Baseline risk", "Within-drug error vs no-error MH death OR", PALETTE["vermil"]),
    ("5. Demographics", "Logistic OR adjusted for age, sex, year", PALETTE["teal"]),
    ("6. Analytic choices", "32-specification vibration + 6 taxonomies", PALETTE["slate"]),
    ("7. Unmeasured bias", "Empirical null N(0.9, 1.5) + E-values", PALETTE["ink"]),
]
yy = 9.05
for threat, step, col in protorows:
    axd.add_patch(FancyBboxPatch((0.08, yy - 0.44), 3.45, 0.88,
                                 boxstyle="round,pad=0.03,rounding_size=0.08",
                                 fc=col, ec="none", alpha=0.14))
    axd.text(0.24, yy, threat, fontsize=6.5, fontweight="bold", va="center", color=PALETTE["ink"])
    axd.add_patch(FancyArrowPatch((3.62, yy), (4.05, yy), arrowstyle="-|>", mutation_scale=8, lw=1.0, color=col))
    axd.text(4.15, yy, step, fontsize=6.5, va="center", color=PALETTE["ink"])
    yy -= 1.28

save_pubfig(fig, "FigureS2", OUT_DIR)
print("Saved Figure S2 v2")
