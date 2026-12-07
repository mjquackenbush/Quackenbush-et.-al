#!/usr/bin/env python3
"""Lesion-level CD20+ / CD8A+ density as a swarm + violin plot (replaces the reverse-cumulative panel).

Usage: python3 lesion_density_swarm.py INPUT.txt OUTDIR [--aggregate-frac 0.5]

INPUT.txt is the same QuPath annotation export read by lesion_lymphocyte_density.py. Every lesion is one dot.
Zero-density lesions sit in a labelled band below the axis break, and a dashed line marks the
non-lesion (healthy) liver density. Percentages for each zone are printed on the plot.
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
INK, MUTED = "#222222", "#6b6b6b"
COLOUR_B, COLOUR_T = "#0072B2", "#D55E00"

ap = argparse.ArgumentParser()
ap.add_argument("src")
ap.add_argument("out")
ap.add_argument("--aggregate-frac", type=float, default=0.5)
ap.add_argument("--lesion-class", default="Tumor")
ap.add_argument("--reference-class", default="Stroma")
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)

d = pd.read_csv(args.src, sep="\t")
d.columns = COLUMNS
d["mouse"] = d["image"].str.extract(r"^WK\d+-(M\d+)")[0]
les = d[d.cls == args.lesion_class].copy()
ref = d[d.cls == args.reference_class]
mm2 = les.area / 1e6
les["B_d"], les["T_d"] = les.B / mm2, les["T"] / mm2
les["aggregate_like"] = (les.B / les.n) > args.aggregate_frac
ref_mm2 = ref.area.sum() / 1e6
REF = {"B_d": ref.B.sum() / ref_mm2, "T_d": ref["T"].sum() / ref_mm2}
main = les[~les.aggregate_like]
mice = sorted(main.mouse.dropna().unique())

names = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update({
    "font.family": next((f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in names), "sans-serif"),
    "font.size": 6, "axes.linewidth": 0.5, "pdf.fonttype": 42, "svg.fonttype": "none"})


def swarm_x(logy, width, step):
    """Beeswarm offsets: place points in order of y, pushing sideways until they no longer overlap."""
    order = np.argsort(logy)
    x = np.zeros(len(logy))
    placed = []
    for i in order:
        k = 0
        while True:
            cand = 0.0 if k == 0 else ((k + 1) // 2) * step * (1 if k % 2 else -1)
            if all((cand - px) ** 2 + ((logy[i] - py) / ysc) ** 2 > step ** 2 for px, py in placed):
                break
            k += 1
        x[i] = np.clip(cand, -width, width)
        placed.append((x[i], logy[i]))
    return x


def panel(ax, col, colour, label, letter):
    global ysc
    v = main[col].values
    pos = v[v > 0]
    floor = 10 ** (np.floor(np.log10(pos.min())) - 0.7)       # where the zero band sits
    ymax = 1.6 * max(pos.max(), les[col].max() if col == 'B_d' else 0)
    y = np.where(v > 0, v, floor)
    ly = np.log10(y)
    ysc = (np.log10(ymax) - np.log10(floor)) * 0.45           # converts log-y distance to x-axis units for a ~7 pt dot
    x = swarm_x(ly, width=0.7, step=0.052)

    # violin of the non-zero lesions (context only; the dots are the data)
    vp = ax.violinplot(np.log10(pos), positions=[0], widths=0.9, showextrema=False)
    for b in vp["bodies"]:
        b.set_facecolor(colour); b.set_alpha(0.12); b.set_edgecolor("none")
        path = b.get_paths()[0].vertices; path[:, 1] = 10 ** path[:, 1]
    ax.set_yscale("log")
    ax.scatter(x, y, s=7, marker='o', facecolor=colour, edgecolor='white', linewidth=0.2, alpha=0.85, zorder=3)
    ex = les[les.aggregate_like] if col == 'B_d' else les.iloc[0:0]   # aggregates are defined by B cells: drawn on the B panel only
    exy = np.where(ex[col] > 0, ex[col], floor)
    ax.scatter(np.random.default_rng(0).uniform(-0.3, 0.3, len(ex)), exy, s=7, facecolor="none",
               edgecolor=MUTED, linewidth=0.5, zorder=2, label=None)

    ax.axhline(REF[col], color=INK, lw=0.7, ls=(0, (4, 2)), zorder=4)
    ax.axhline(floor * 2.2, color=MUTED, lw=0.4, zorder=1)      # break between "zero" and measured
    ax.set_ylim(floor / 1.6, ymax)
    ax.set_xlim(-0.8, 1.9)
    ax.set_xticks([])
    ticks = [t for t in 10.0 ** np.arange(0, 6) if floor * 2.2 < t <= ymax]
    ax.set_yticks([floor] + ticks)
    ax.set_yticklabels(["0"] + [f"$10^{{{int(np.log10(t))}}}$" for t in ticks])
    ax.minorticks_off()
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
    ax.tick_params(width=0.5, length=2.5, colors=INK)
    ax.set_ylabel(f"{label} density (cells/mm²)", color=INK)

    n = len(v)
    pz = 100 * (v == 0).mean()
    pa = 100 * (v >= REF[col]).mean()
    pb = 100 - pz - pa
    kw = dict(fontsize=5.5, va="center", ha="left")
    ax.text(0.95, floor, f"{pz:.0f}%  no cells detected", color=MUTED, **kw)
    ax.text(0.95, np.sqrt(REF[col] * floor * 2.2) , f"{pb:.0f}%  detected, below\n      healthy liver", color=MUTED, **kw)
    ax.text(0.95, REF[col] * 3.0, f"{pa:.0f}%  at or above\n      healthy liver", color=colour,
            fontweight="bold", **kw)
    ax.text(0.95, REF[col] * 0.93, f"healthy liver mean\n({REF[col]:.0f} cells/mm²)", color=INK, fontsize=5, va="top")
    ax.set_title(f"{label}", color=colour, fontsize=7, fontweight="bold", loc="left")
    ax.text(-0.28, 1.1, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top")
    return dict(label=label, n=n, zero=pz, below=pb, above=pa,
                median=float(np.median(v)), median_vs_ref=float(np.median(v) / REF[col]))


fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.7), constrained_layout=True)
r1 = panel(a1, "B_d", COLOUR_B, "CD20$^{+}$ B cell", "a")
r2 = panel(a2, "T_d", COLOUR_T, "CD8A$^{+}$ T cell", "b")
for ext in ("pdf", "svg", "png"):
    fig.savefig(os.path.join(args.out, f"lesion_lymphocyte_swarm.{ext}"), dpi=300, bbox_inches="tight")

summ = pd.DataFrame([r1, r2])
summ.to_csv(os.path.join(args.out, "swarm_zone_summary.csv"), index=False)
print(summ.to_string(index=False))
print(f"lesions analysed {len(main)} from {len(mice)} mice; aggregate-like excluded {int(les.aggregate_like.sum())}")
