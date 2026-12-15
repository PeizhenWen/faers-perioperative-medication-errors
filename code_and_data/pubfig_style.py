#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pubfig_style.py — Native 170.0 mm (6.693 in) double-column publication figure style.
Standalone deposit version (writes editable vector PDF + 300-DPI PNG to ../Figures).
"""
import os
import matplotlib as mpl
import matplotlib.pyplot as plt

WIDTH_170MM_IN = 170.0 / 25.4  # 6.692913 inches = 170.00 mm

PALETTE = {
    "black":   "#000000",
    "orange":  "#E69F00",
    "sky":     "#56B4E9",
    "green":   "#009E73",
    "yellow":  "#F0E442",
    "blue":    "#0072B2",
    "vermil":  "#D55E00",
    "purple":  "#CC79A7",
    "amber":   "#C87D00",
    "teal":    "#0F766E",
    "slate":   "#475569",
    "grey":    "#7B848F",
    "ltgrey":  "#E5E7EB",
    "bgsoft":  "#F8FAFC",
    "ink":     "#1E293B",
}

SEQ_BLUE = ["#EFF6FF", "#BFDBFE", "#60A5FA", "#1D4ED8", "#1E3A8A"]
DIVERGING = ["#2166AC", "#67A9CF", "#F0EFEC", "#EF8A62", "#B2182B"]


def apply_style(base_fontsize: float = 7.4) -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": base_fontsize,
        "axes.titlesize": 8.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 7.3,
        "axes.linewidth": 0.75,
        "axes.edgecolor": PALETTE["ink"],
        "axes.grid": False,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "xtick.labelsize": 6.6,
        "ytick.labelsize": 6.6,
        "legend.frameon": False,
        "legend.fontsize": 6.6,
        "savefig.dpi": 300,
        "figure.dpi": 150,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def despine(ax, top=True, right=True, left=False, bottom=False) -> None:
    for side, off in (("top", top), ("right", right), ("left", left), ("bottom", bottom)):
        if off:
            ax.spines[side].set_visible(False)


def panel_letter(ax, letter: str, x: float = -0.14, y: float = 1.08, size: float = 10.5) -> None:
    ax.text(x, y, letter.upper(), transform=ax.transAxes, fontsize=size,
            fontweight="bold", va="top", ha="left", color=PALETTE["ink"])


def save_pubfig(fig, stem: str, outdir: str) -> None:
    """Save native 170.0 mm vector PDF + 300-DPI PNG."""
    os.makedirs(outdir, exist_ok=True)
    fig.savefig(os.path.join(outdir, f"{stem}.pdf"), facecolor="white")
    fig.savefig(os.path.join(outdir, f"{stem}.png"), dpi=300, facecolor="white")


def savefig(fig, stem: str, outdir: str = ".") -> None:
    """Backward-compatible alias for save_pubfig."""
    save_pubfig(fig, stem, outdir)


def barcats(ax, labels, values, horizontal=False, **kw):
    """String-axis-safe bar chart helper."""
    pos = list(range(len(labels)))
    if horizontal:
        bars = ax.barh(pos, values, **kw)
        ax.set_yticks(pos)
        ax.set_yticklabels(labels)
    else:
        bars = ax.bar(pos, values, **kw)
        ax.set_xticks(pos)
        ax.set_xticklabels(labels)
    return bars
