#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 1 — Case-selection & blinded cohort-validation cascade (A) and 3-stage de-confounded architecture (B)."""
import os, json
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from pubfig_style import WIDTH_170MM_IN, PALETTE, apply_style, save_pubfig

DATA = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.abspath(os.path.join(DATA, "..", "Figures"))

F = json.load(open(os.path.join(DATA, "flow_counts.json")))
D = json.load(open(os.path.join(DATA, "decision_points.json")))
V = json.load(open(os.path.join(DATA, "cohort_validation_clinician.json")))
def k(n): return f"{n:,}"

apply_style(7.0)
fig = plt.figure(figsize=(WIDTH_170MM_IN, 5.45))
fig.subplots_adjust(left=0.012, right=0.988, top=0.925, bottom=0.018, wspace=0.055)

axa = fig.add_subplot(1, 2, 1)
axb = fig.add_subplot(1, 2, 2)
for ax in (axa, axb):
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 13.6)
    ax.axis("off")

def rbox(ax, x, y, w, h, fc, ec, lw=0.85, ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.14",
                                fc=fc, ec=ec, lw=lw, ls=ls))

def cbox(ax, x, y, w, h, title, sub, fc, ec=None, tc=None):
    rbox(ax, x, y, w, h, fc, ec or PALETTE["ink"], lw=0.85)
    ax.text(x + w/2, y + h*0.64, title, ha="center", va="center",
            fontsize=7.0, fontweight="bold", color=tc or PALETTE["ink"])
    ax.text(x + w/2, y + h*0.26, sub, ha="center", va="center",
            fontsize=6.55, color=tc or PALETTE["ink"])

def darrow(ax, x, y0, y1, note=None, nx=None):
    ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>",
                                 mutation_scale=9.0, lw=0.9, color=PALETTE["ink"]))
    if note:
        ax.text(nx if nx is not None else x + 0.22, (y0 + y1)/2, note,
                ha="left", va="center", fontsize=6.45, linespacing=1.12, color=PALETTE["slate"])

# ---------------- Panel A ----------------
axa.text(0.10, 14.02, "A", fontsize=10.5, fontweight="bold", va="top", ha="left", color=PALETTE["ink"])
axa.text(0.70, 13.97, "Case-selection & validation cascade", fontsize=8.0, fontweight="bold",
         va="top", ha="left", color=PALETTE["ink"])

cx, cw, ch = 0.15, 6.05, 1.32
dedup_rows = F["raw_demo_rows"] - F["deduped_cases_N"] - F["deleted_cases"]

cbox(axa, cx, 11.95, cw, ch,
     "FAERS ASCII (2012Q4–2026Q1)",
     f"{k(F['raw_demo_rows'])} records (54 quarters)",
     "#EFF6FF")
darrow(axa, cx + 1.05, 11.95, 10.58,
       f"Case-level deduplication:\n−{k(dedup_rows)} version rows\n−{k(F['deleted_cases'])} deleted cases",
       nx=cx + 1.30)

cbox(axa, cx, 9.22, cw, ch,
     "Unique safety cases",
     f"N = {k(F['deduped_cases_N'])}",
     "#DBEAFE")

# Side FAERS-wide background cards
axa.text(8.18, 10.74, "FAERS-wide", ha="center", va="bottom",
         fontsize=6.45, style="italic", color=PALETTE["slate"])
rbox(axa, 6.50, 9.88, 3.35, 0.78, "#F8FAFC", PALETTE["grey"], lw=0.7)
axa.text(8.175, 10.42, "Fatal cases (8.6%)", ha="center", va="center", fontsize=6.5, fontweight="bold", color=PALETTE["ink"])
axa.text(8.175, 10.07, k(F["death_reports"]), ha="center", va="center", fontsize=6.6, fontweight="bold", color=PALETTE["vermil"])

rbox(axa, 6.50, 8.92, 3.35, 0.84, "#F8FAFC", PALETTE["grey"], lw=0.7)
axa.text(8.175, 9.50, "Error report space", ha="center", va="center", fontsize=6.5, fontweight="bold", color=PALETTE["ink"])
axa.text(8.175, 9.13, f"{k(F['ME_report_space'])} (5.3%)", ha="center", va="center", fontsize=6.55, color=PALETTE["ink"])

axa.plot([cx + cw, 6.50], [10.12, 10.25], ls=":", lw=0.8, color=PALETTE["grey"])
axa.plot([cx + cw, 6.50], [9.62, 9.35], ls=":", lw=0.8, color=PALETTE["grey"])

darrow(axa, cx + 1.05, 9.22, 7.98,
       f"26 high-alert drugs (primary suspect)\n−{k(D['abuse_excluded_panel'])} abuse/intentional excluded",
       nx=cx + 1.30)

cbox(axa, cx, 6.62, cw, ch,
     "Panel primary-suspect reports",
     f"N = {k(F['panel_PS_anyroute'])} (any route)",
     "#BFDBFE")

darrow(axa, cx + 1.05, 6.62, 5.38,
       "18 perioperative-compatible routes\n(IV, neuraxial, regional, inhalational)",
       nx=cx + 1.30)

cbox(axa, cx, 4.02, cw, ch,
     "Perioperative analysis cohort",
     f"N = {k(F['panel_PS_perioperative'])} ({k(F['panel_PS_periop_with_error'])} error reports)",
     PALETTE["blue"], ec=PALETTE["ink"], tc="white")

darrow(axa, cx + 1.05, 4.02, 2.95,
       "Stratified sample (150 in + 50 out)",
       nx=cx + 1.30)

rbox(axa, 0.15, 0.25, 9.70, 2.62, "#F0FDFA", PALETTE["teal"], lw=0.9, ls="--")
axa.text(5.0, 2.52,
         f"Triplicate blinded cohort audit (n = 200; κ = {V['agreement']['fleiss_kappa']:.2f})",
         ha="center", va="center", fontsize=6.9, fontweight="bold", color=PALETTE["teal"])
axa.text(0.42, 1.88,
         "• Unanimous: 155/200; pairwise κ = 0.70–0.88",
         ha="left", va="center", fontsize=6.5, color=PALETTE["ink"])
axa.text(0.42, 1.24,
         "• Core 7 drugs: 94.6% determinate PPV (82.3–98.5%)",
         ha="left", va="center", fontsize=6.5, color=PALETTE["ink"])
axa.text(0.42, 0.60,
         "• Epinephrine (4.8%) & fentanyl (17.6%) set aside",
         ha="left", va="center", fontsize=6.5, color=PALETTE["ink"])

# ---------------- Panel B ----------------
axb.text(0.10, 14.02, "B", fontsize=10.5, fontweight="bold", va="top", ha="left", color=PALETTE["ink"])
axb.text(0.70, 13.97, "De-confounded signal architecture", fontsize=8.0, fontweight="bold",
         va="top", ha="left", color=PALETTE["ink"])

rbox(axb, 0.15, 10.35, 4.95, 2.92, "#F8FAFC", PALETTE["blue"], lw=0.8)
axb.text(2.625, 12.90, "26 workstation drugs", ha="center", va="center",
         fontsize=6.9, fontweight="bold", color=PALETTE["blue"])
for idx, dl in enumerate([
    "• NMBA (5), Reversal (2)",
    "• Local (3), Inhaled (3)",
    "• IV anaesthetics (4)",
    "• Vaso (4), Opioid (3), Other (2)",
]):
    axb.text(0.35, 12.26 - idx*0.50, dl, ha="left", va="center", fontsize=6.45, color=PALETTE["ink"])

rbox(axb, 5.35, 10.35, 4.50, 2.92, "#F8FAFC", PALETTE["vermil"], lw=0.8)
axb.text(7.60, 12.90, "4 MedDRA error types", ha="center", va="center",
         fontsize=6.9, fontweight="bold", color=PALETTE["vermil"])
for idx, (elab, ecol) in enumerate([
    ("Wrong route (9 PTs)", PALETTE["blue"]),
    ("LASA / wrong drug (7)", PALETTE["vermil"]),
    ("Dosing error (13 PTs)", PALETTE["green"]),
    ("Timing / other (13 PTs)", PALETTE["orange"]),
]):
    yy = 12.16 - idx*0.52
    axb.add_patch(FancyBboxPatch((5.58, yy - 0.17), 4.04, 0.36,
                                 boxstyle="round,pad=0.02,rounding_size=0.07",
                                 fc=ecol, ec="none", alpha=0.92))
    axb.text(7.60, yy + 0.01, elab, ha="center", va="center",
             fontsize=6.45, fontweight="bold", color="white")

axb.add_patch(FancyArrowPatch((2.625, 10.32), (4.65, 9.68), arrowstyle="-|>", mutation_scale=8.5, lw=0.85, color=PALETTE["slate"]))
axb.add_patch(FancyArrowPatch((7.60, 10.32), (5.35, 9.68), arrowstyle="-|>", mutation_scale=8.5, lw=0.85, color=PALETTE["slate"]))

# Stage 1
rbox(axb, 0.15, 7.20, 9.70, 2.42, "#EFF6FF", PALETTE["blue"], lw=0.85)
axb.text(5.0, 9.24, "Stage 1 · Reporting disproportionality (104 cells)",
         ha="center", va="center", fontsize=6.95, fontweight="bold", color=PALETTE["blue"])
axb.text(5.0, 8.50, "ROR · PRR · IC025 · EBGM + BH FDR (q < 0.05)",
         ha="center", va="center", fontsize=6.5, color=PALETTE["ink"])
axb.text(5.0, 7.72, "Tested across 6 MedDRA taxonomies → 34 signals\n(19/26 LASA invariant across all 6 taxonomies)",
         ha="center", va="center", fontsize=6.45, linespacing=1.18, color=PALETTE["slate"])

darrow(axb, 5.0, 7.20, 6.58)

# Stage 2
rbox(axb, 0.15, 3.85, 9.70, 2.68, "#FFF7ED", PALETTE["vermil"], lw=0.9)
axb.text(5.0, 6.16, "Stage 2 · Collider-free fatal & within-drug models",
         ha="center", va="center", fontsize=6.95, fontweight="bold", color=PALETTE["vermil"])
axb.text(5.0, 5.38, "Death vs non-death ROR in 918,917 error space\n+ logistic OR adjusted for age, sex, report year",
         ha="center", va="center", fontsize=6.5, linespacing=1.18, color=PALETTE["ink"])
axb.text(5.0, 4.35, "Within-drug Mantel–Haenszel active comparator\nneutralizes drug baseline lethality & channelling",
         ha="center", va="center", fontsize=6.45, linespacing=1.18, color=PALETTE["slate"])

darrow(axb, 5.0, 3.85, 3.22)

# Stage 3
rbox(axb, 0.15, 0.25, 9.70, 2.92, "#F8FAFC", PALETTE["ink"], lw=0.9)
axb.text(5.0, 2.80, "Stage 3 · Six-axis de-confounding & calibration",
         ha="center", va="center", fontsize=6.95, fontweight="bold", color=PALETTE["ink"])
axb.text(0.42, 2.16, "1. US vs ex-US provenance   2. Surgical indication %",
         ha="left", va="center", fontsize=6.45, color=PALETTE["ink"])
axb.text(0.42, 1.56, "3. Within-drug death OR     4. Non-fatal LT ROR",
         ha="left", va="center", fontsize=6.45, color=PALETTE["ink"])
axb.text(0.42, 0.96, "5. Empirical null N(0.9, 1.5) + BH FDR recalibration",
         ha="left", va="center", fontsize=6.45, color=PALETTE["ink"])
axb.text(0.42, 0.48, "6. Published cases (n = 27) & Canada Vigilance",
         ha="left", va="center", fontsize=6.45, color=PALETTE["slate"])

save_pubfig(fig, "Figure1", OUT_DIR)
print("Saved Figure 1 v2")
