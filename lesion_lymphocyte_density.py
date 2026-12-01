#!/usr/bin/env python3
"""Lesion-level CD20+ B-cell and CD8A+ T-cell density from a QuPath annotation export.

Usage: python3 lesion_lymphocyte_density.py INPUT.txt OUTDIR [--aggregate-frac 0.5]

See README.md for input format, method and limitations.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager

COLUMNS = ["image", "oid", "otype", "cls", "parent", "n", "B", "T", "dbl", "area"]
UM2_PER_MM2 = 1e6
CLASSIFIER_PIXEL_AREA_UM2 = 430.95
INK, MUTED = "#222222", "#6b6b6b"
COLOUR_B, COLOUR_T = "#0072B2", "#D55E00"
XMIN_B, XMIN_T = 10, 1
PANEL_WIDTH_MM = 89

ap = argparse.ArgumentParser()
ap.add_argument("src", help="QuPath measurements export (.txt, tab-delimited)")
ap.add_argument("out", help="output directory (created if missing)")
ap.add_argument("--aggregate-frac", type=float, default=0.5,
                help="lesions with CD20+ fraction of cells above this are treated as "
                     "B-cell-aggregate-like and excluded from the main curves (default 0.5)")
ap.add_argument("--lesion-class", default="Tumor", help="QuPath class of lesion annotations")
ap.add_argument("--reference-class", default="Stroma", help="QuPath class of non-lesion tissue")
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)

d = pd.read_csv(args.src, sep="\t")
d.columns = COLUMNS
d["mouse"] = d["image"].str.extract(r"^WK\d+-(M\d+)")[0]

lesions = d[d.cls == args.lesion_class].copy()
ref = d[d.cls == args.reference_class]

lesions["mm2"] = lesions.area / UM2_PER_MM2
lesions["B_per_mm2"] = lesions.B / lesions.mm2
lesions["T_per_mm2"] = lesions["T"] / lesions.mm2
lesions["B_frac"] = lesions.B / lesions.n
lesions["aggregate_like"] = lesions.B_frac > args.aggregate_frac

ref_B = ref.B.sum() / (ref.area.sum() / UM2_PER_MM2)
ref_T = ref["T"].sum() / (ref.area.sum() / UM2_PER_MM2)

main = lesions[~lesions.aggregate_like]
lesions.drop(columns=["oid", "otype", "parent"]).to_csv(
    os.path.join(args.out, "lesion_level_densities.csv"), index=False)

names = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update({
    "font.family": next((f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
                         if f in names), "sans-serif"),
    "font.size": 6, "axes.linewidth": 0.5,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "svg.fonttype": "none",
})


def exceedance(ax, values, xmin, color, ref_value, title):
    """Percent of lesions with density >= x; zero-density lesions stay in the denominator."""
    a = np.asarray(values, float)
    n = len(a)
    pos = np.maximum(np.sort(a[a > 0]), xmin)
    y = 100 * (n - np.arange(len(pos)) - (n - len(pos))) / n
    ax.step(np.r_[xmin, pos], np.r_[100 * len(pos) / n, y], where="post", color=color, lw=1.2)
    zero_pct = 100 * (a == 0).mean()
    if zero_pct >= 1:
        ax.text(xmin * 1.15, 100 * len(pos) / n + 2.5, f"{zero_pct:.0f}% of lesions: 0 cells",
                color=MUTED, fontsize=5)
    ax.axvline(ref_value, color=MUTED, lw=0.6, ls=(0, (3, 2)))
    ax.text(ref_value * 1.1, 6, "non-lesion\nliver mean", color=MUTED, fontsize=5)
    ax.set_xscale("log")
    ax.set_xlim(xmin, None)
    ax.set_ylim(0, 102)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(width=0.5, length=2.5, colors=INK)
    ax.set_ylabel("Lesions with density ≥ x (%)", color=INK)
    ax.text(0.98, 0.98, title, color=color, fontsize=6.5, fontweight="bold",
            transform=ax.transAxes, va="top", ha="right")


mm = PANEL_WIDTH_MM / 25.4
fig, (axB, axT) = plt.subplots(1, 2, figsize=(2 * mm * 0.95 + 0.2, 2.3), constrained_layout=True)

all_B = np.sort(np.maximum(lesions.B_per_mm2.values, XMIN_B))
y_all = 100 * (1 - np.arange(len(all_B)) / len(all_B))
axB.step(np.r_[XMIN_B, all_B], np.r_[100, y_all], where="post",
         color=MUTED, lw=0.6, ls=(0, (1.5, 1.5)))
exceedance(axB, main.B_per_mm2, XMIN_B, COLOUR_B, ref_B, "CD20+ B cells")
axB.set_xlabel("B-cell density in lesion (cells/mm²)", color=INK)
axB.text(0.03, 0.30, f"all lesions\n(n={len(lesions)}; dotted)", color=MUTED, fontsize=5,
         transform=axB.transAxes)

exceedance(axT, main.T_per_mm2, XMIN_T, COLOUR_T, ref_T, "CD8A+ T cells")
axT.set_xlabel("CD8A+ T-cell density in lesion (cells/mm²)", color=INK)

for ax, letter in zip((axB, axT), "ab"):
    ax.text(-0.22, 1.08, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top")
fig.text(0.5, -0.04,
         f"Solid: n = {len(main)} lesions from {main.mouse.nunique()} mice; "
         f"{int(lesions.aggregate_like.sum())} B-cell-aggregate-like objects "
         f"(>{args.aggregate_frac:.0%} CD20+ cells) excluded. "
         "Dashed line: mean density in non-lesion tissue of the same sections.",
         ha="center", fontsize=5, color=MUTED)
for ext in ("pdf", "svg", "png"):
    fig.savefig(os.path.join(args.out, f"lesion_lymphocyte_exceedance.{ext}"),
                dpi=300, bbox_inches="tight")

rows = []
specs = (("B cells (CD20+)", "B_per_mm2", [1, 100, round(ref_B), 500, 1000]),
         ("CD8A+ T cells", "T_per_mm2", [0.001, 10, round(ref_T), 25, 50, 100, 200]))
for cell, col, thresholds in specs:
    for t in thresholds:
        k = int((main[col] >= t).sum())
        rows.append({"cell": cell, "threshold_cells_per_mm2": t,
                     "pct_lesions_ge": round(100 * k / len(main), 1),
                     "n_lesions_ge": k, "n_lesions": len(main)})
summary = pd.DataFrame(rows)
summary.to_csv(os.path.join(args.out, "exceedance_summary.csv"), index=False)

both = ((main.B_per_mm2 >= ref_B) & (main.T_per_mm2 >= ref_T)).mean()
neither = ((main.B_per_mm2 < ref_B) & (main.T_per_mm2 < ref_T)).mean()
px = lesions.area / CLASSIFIER_PIXEL_AREA_UM2
print(summary.to_string(index=False))
print(f"\nlesions total {len(lesions)} | aggregate-like excluded {int(lesions.aggregate_like.sum())} | "
      f"analysed {len(main)} | mice {main.mouse.nunique()}")
print(f"reference density (non-lesion): B {ref_B:.1f}/mm2, CD8A {ref_T:.1f}/mm2")
print(f"zero-cell lesions: B {(main.B == 0).mean():.1%}, CD8A {(main['T'] == 0).mean():.1%}")
print(f"above reference for both: {both:.1%} | below for both: {neither:.1%}")
print(f"max deviation of lesion area from whole multiples of {CLASSIFIER_PIXEL_AREA_UM2} um2: "
      f"{(px - px.round()).abs().max():.3f} px")
