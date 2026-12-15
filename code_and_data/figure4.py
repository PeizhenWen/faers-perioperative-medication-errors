#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4 — Multi-algorithm concordance (A), sensitivity (B), LASA co-reported pairs (C), and seriousness gradient (D)."""
import os
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FixedFormatter
from pubfig_style import WIDTH_170MM_IN, PALETTE, apply_style, despine, save_pubfig

DATA = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.abspath(os.path.join(DATA, "..", "Figures"))

s  = pd.read_csv(os.path.join(DATA, "signals_stage2.csv"))
mc = pd.read_csv(os.path.join(DATA, "signals_multicondition.csv"))
A  = pd.read_csv(os.path.join(DATA, "confusion_pairs.csv"))
B  = pd.read_csv(os.path.join(DATA, "severity_gradient.csv"))

apply_style(7.0)
fig = plt.figure(figsize=(WIDTH_170MM_IN, 6.25))
gs = GridSpec(2, 2, figure=fig, height_ratios=[0.88, 1.25], width_ratios=[1.04, 1.0],
              left=0.195, right=0.980, top=0.945, bottom=0.080, hspace=0.38, wspace=0.44)

# ---- Panel A: Algorithm concordance ----
axa = fig.add_subplot(gs[0, 0])
n_ror = int(((s.ROR_lo > 1) & (s.a >= 3)).sum())
n_prr = int(((s.PRR >= 2) & (s.a >= 3)).sum())
n_ic  = int(((s.IC025 > 0) & (s.a >= 3)).sum())
n_eb  = int(((s.EB05_gps > 1) & (s.a >= 3)).sum())
n_all = int(s.signal.sum())
labels = ["ROR\nlo>1", "PRR\n≥2", "IC025\n>0", "EB05\n>1", "Signal\nrule"]
vals = [n_ror, n_prr, n_ic, n_eb, n_all]
cols = [PALETTE["sky"]]*4 + [PALETTE["blue"]]
pos = np.arange(len(labels))
axa.bar(pos, vals, color=cols, width=0.62, zorder=3)
for i, v in enumerate(vals):
    axa.text(i, v + 0.9, str(v), ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=PALETTE["ink"])
axa.set_xticks(pos); axa.set_xticklabels(labels, fontsize=6.5)
axa.set_ylabel("Signals (of 104 cells)", fontsize=7.0)
axa.set_ylim(0, 50)
axa.text(0.50, 0.94, "LASA = 19/26 across all 6 MedDRA taxonomies",
         transform=axa.transAxes, ha="center", va="top", fontsize=6.45,
         fontweight="bold", color=PALETTE["teal"])
axa.set_title("Multi-algorithm concordance", fontsize=7.8, pad=5)
despine(axa)
axa.text(-0.42, 1.12, "A", transform=axa.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel B: Sensitivity (broad route & PS+SS) ----
axb = fig.add_subplot(gs[0, 1])
piv = mc.pivot_table(index=["drug", "error_cat"], columns="condition", values="EBGM_gps").reset_index().dropna()
lim = (0.3, 140)
axb.plot(lim, lim, ls="--", lw=0.8, color=PALETTE["grey"])
axb.scatter(piv.main_narrowPS.clip(*lim), piv.sensRoute_broadPS.clip(*lim), s=15, c=PALETTE["green"],
            alpha=0.75, edgecolor="white", linewidth=0.3, label="Broad route (33 signals)")
axb.scatter(piv.main_narrowPS.clip(*lim), piv.sensRole_narrowPSSS.clip(*lim), s=16, c=PALETTE["orange"],
            alpha=0.75, edgecolor="white", linewidth=0.3, marker="^", label="PS + secondary (31)")
axb.set_xscale("log"); axb.set_yscale("log")
axb.set_xlim(*lim); axb.set_ylim(*lim)
axb.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axb.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axb.yaxis.set_major_locator(FixedLocator([1, 10, 100]))
axb.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axb.set_xlabel("EBGM — main (narrow, PS)", fontsize=7.0)
axb.set_ylabel("EBGM — sensitivity", fontsize=7.0)
axb.legend(loc="upper left", fontsize=6.45, handletextpad=0.25, labelspacing=0.22)
axb.set_title("Route & suspect-role sensitivity", fontsize=7.8, pad=5)
despine(axb)
axb.text(-0.34, 1.12, "B", transform=axb.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel C: Co-reported panel drugs on LASA reports (differentiating swaps vs routine mixtures) ----
axc = fig.add_subplot(gs[1, 0])
top = A[A.n_reports >= 4].sort_values("n_reports").tail(15).copy().reset_index(drop=True)
COADMIN = {
    ("epinephrine", "lidocaine"), ("bupivacaine", "epinephrine"), ("bupivacaine", "lidocaine"),
    ("bupivacaine", "fentanyl"), ("atracurium", "midazolam"), ("rocuronium", "sugammadex")
}
DSHORT = {"tranexamic acid": "TXA", "epinephrine": "epi", "phenylephrine": "phenyleph.", "succinylcholine": "succinylch."}
def is_co(r): return (r.drug_a, r.drug_b) in COADMIN or (r.drug_b, r.drug_a) in COADMIN
def plab(r):
    a, b = DSHORT.get(r.drug_a, r.drug_a), DSHORT.get(r.drug_b, r.drug_b)
    return f"{a}↔{b}" + (" ‡" if is_co(r) else "")

yc = np.arange(len(top))
norm = Normalize(0, 0.80); cmap = plt.get_cmap("OrRd")
for i, r in enumerate(top.itertuples()):
    co = is_co(r)
    fc = "#E2E8F0" if co else cmap(norm(r.cfr))
    ec = PALETTE["grey"] if co else PALETTE["ink"]
    b = axc.barh(i, r.n_reports, color=fc, edgecolor=ec, linewidth=0.5, height=0.68, zorder=3)
    if co:
        b[0].set_hatch("///")
    cfr_tag = f" ({r.cfr*100:.0f}%†)" if (r.cfr >= 0.20 and not co) else (f" ({r.cfr*100:.0f}%)" if r.cfr >= 0.20 else "")
    axc.text(r.n_reports + 0.35, i, f"{int(r.n_reports)}{cfr_tag}",
             va="center", fontsize=6.45, fontweight="bold" if not co else "normal",
             color=PALETTE["slate"] if co else PALETTE["ink"])

axc.set_yticks(yc)
axc.set_yticklabels([plab(r) for r in top.itertuples()], fontsize=6.45)
for tick, r in zip(axc.get_yticklabels(), top.itertuples()):
    if not is_co(r):
        tick.set_fontweight("bold")
    else:
        tick.set_color(PALETTE["slate"])
axc.set_xlim(0, 26.5)
axc.set_xlabel("Co-reports in LASA cases (n; ‡ routine mixture)", fontsize=6.9)
axc.set_title("Co-reported drugs on LASA reports", fontsize=7.8, pad=5)
sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
cb = fig.colorbar(sm, ax=axc, orientation="horizontal", fraction=0.040, pad=0.14, ticks=[0, 0.2, 0.4, 0.6, 0.8])
cb.ax.set_xticklabels(["0%", "20%", "40%", "60%", "80%"], fontsize=6.45)
cb.set_label("Swap-pair reporting case-fatality († ≥20%)", fontsize=6.5, labelpad=2)
despine(axc)
axc.text(-0.42, 1.07, "C", transform=axc.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

# ---- Panel D: Harm beyond mortality (seriousness vs death) ----
axd = fig.add_subplot(gs[1, 1])
d = B[B.n_reports >= 10].copy()
d["ROR_death"] = d["ROR_death"].clip(0.3, 300)
d["ROR_serious"] = d["ROR_serious"].clip(0.3, 300)
sig = d[d.signal_serious == 1]; nsig = d[d.signal_serious == 0]
lim2 = (0.25, 480)

# Shade upper-left non-fatal serious zone
axd.fill_between([0.25, 480], [0.25, 480], [480, 480], color="#FFF7ED", alpha=0.55, zorder=0)
axd.plot(lim2, lim2, ls="--", lw=0.8, color=PALETTE["grey"], zorder=1)
axd.axhline(1, ls=":", lw=0.7, color=PALETTE["grey"]); axd.axvline(1, ls=":", lw=0.7, color=PALETTE["grey"])
axd.scatter(nsig.ROR_death, nsig.ROR_serious, s=15, c=PALETTE["grey"], alpha=0.55, edgecolor="white", linewidth=0.3, zorder=2)
axd.scatter(sig.ROR_death, sig.ROR_serious, s=22, c=PALETTE["vermil"], alpha=0.88, edgecolor="white", linewidth=0.35, zorder=3)

ann = {
    ("norepinephrine", "LASA"): ("norepi·LASA", (9, 13)),
    ("epinephrine", "RouteError"): ("epi·route", (4, -24)),
    ("tranexamic acid", "RouteError"): ("TXA·route", (16, 10)),
    ("atracurium", "LASA"): ("atracurium·LASA", (8, 28)),
    ("lidocaine", "RouteError"): ("lidocaine·route", (18, -19)),
}
for r in d.itertuples():
    key = (r.drug, r.error_cat)
    if key in ann:
        txt, off = ann[key]
        axd.scatter([r.ROR_death], [r.ROR_serious], s=46, facecolor="none", edgecolor=PALETTE["ink"], linewidth=0.8, zorder=4)
        axd.annotate(txt, (r.ROR_death, r.ROR_serious), fontsize=6.45, color=PALETTE["ink"],
                     xytext=off, textcoords="offset points", zorder=6,
                     ha="left" if off[0] >= 0 else "right",
                     arrowprops=dict(arrowstyle="-", lw=0.5, color=PALETTE["ink"], shrinkA=0.5, shrinkB=3.5))

axd.text(0.04, 0.95, "Survivable serious harm\n(22 non-fatal signals)", transform=axd.transAxes,
         ha="left", va="top", fontsize=6.45, color=PALETTE["vermil"], fontweight="bold")
axd.set_xscale("log"); axd.set_yscale("log")
axd.set_xlim(*lim2); axd.set_ylim(*lim2)
axd.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axd.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axd.yaxis.set_major_locator(FixedLocator([1, 10, 100]))
axd.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axd.set_xlabel("Fatal ROR (death vs non-death)", fontsize=7.0)
axd.set_ylabel("Serious-outcome ROR", fontsize=7.0)
axd.legend(handles=[
    Line2D([0], [0], marker="o", ls="", mfc=PALETTE["vermil"], mec="w", ms=4.5, label="BH serious signal"),
    Line2D([0], [0], marker="o", ls="", mfc=PALETTE["grey"], mec="w", ms=4.5, label="Not significant"),
], loc="lower right", fontsize=6.45, handletextpad=0.25, labelspacing=0.2)
axd.set_title("Severity gradient beyond mortality", fontsize=7.8, pad=5)
despine(axd)
axd.text(-0.34, 1.07, "D", transform=axd.transAxes, fontsize=10.5, fontweight="bold", va="top", color=PALETTE["ink"])

save_pubfig(fig, "Figure4", OUT_DIR)
print("Saved Figure 4 v2")
