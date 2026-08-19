#!/usr/bin/env python3
"""Figures 1 and 2 for Sunlight-1, rendered from sunlight1_cofactor_ceiling.py output."""
import csv, json, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = os.path.dirname(os.path.abspath(__file__))
OK = {"orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442",
      "blue": "#0072B2", "vermillion": "#D55E00", "purple": "#CC79A7", "grey": "#7F7F7F"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.linewidth": 0.9, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300})

def rd(name):
    with open(os.path.join(HERE, name)) as fh: return list(csv.DictReader(fh))
sweep = rd("sunlight1_relief_sweep.csv")
reas  = rd("sunlight1_reassignment.csv")
dd    = rd("sunlight1_double_dissociation.csv")
meta  = json.load(open(os.path.join(HERE, "sunlight1_cofactor_ceiling.json")))
CEIL  = meta["replete_ceiling"]

SHORT = {"riboflavin/FAD (FADH2:ubiquinone)": "riboflavin/FAD",
         "coenzyme Q10 (Complex III)": "CoQ10 (Cx III)",
         "NAD+ (Complex I)": "NAD$^+$ (Cx I)",
         "ATP synthase": "ATP synthase",
         "Complex II (succinate:quinone)": "Complex II",
         "mitochondrial pyrophosphatase": "mito. PPase"}

# ---------------------------------------------------------------- Figure 1
fig = plt.figure(figsize=(9.2, 3.9))
gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.15], wspace=0.30,
                      left=0.045, right=0.985, top=0.90, bottom=0.145)

ax = fig.add_subplot(gs[0, 0]); ax.set_axis_off(); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
def box(x, y, w, h, text, fc, ec="black", fs=8.4, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12,rounding_size=0.18",
                                linewidth=1.1, edgecolor=ec, facecolor=fc, zorder=2))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs, zorder=3,
            fontweight="bold" if bold else "normal", linespacing=1.35)
def arrow(x1, y1, x2, y2, c="black", ls="-", lw=1.3):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=11,
                                 linewidth=lw, color=c, linestyle=ls, zorder=4,
                                 shrinkA=0, shrinkB=0))
ax.text(0.05, 10.15, "a", fontsize=13, fontweight="bold", va="top")
box(0.4, 7.5, 4.1, 1.5, "relieve the\nComplex IV bound", "#FFF1DC", OK["orange"], bold=True)
box(5.7, 7.5, 3.9, 1.5, "electron transport\nchain", "#E7F2FB", OK["blue"])
arrow(4.5, 8.25, 5.7, 8.25)
box(5.45, 4.15, 4.4, 2.15, "cofactor-dependent nodes\n\nriboflavin/FAD · CoQ10\nNAD$^+$ · copper", "#E4F5EE", OK["green"], fs=7.6)
arrow(7.65, 7.5, 7.65, 6.3)
box(5.7, 1.9, 3.9, 1.5, "ATP", "#F0F0F0", "black", bold=True)
arrow(7.65, 4.15, 7.65, 3.4)
ax.text(0.4, 5.25, "the limitation\nmoves here", fontsize=8.8, color=OK["vermillion"],
        style="italic", ha="left", va="center", fontweight="bold")
arrow(4.05, 5.25, 5.45, 5.25, c=OK["vermillion"], ls="--", lw=1.6)

ax = fig.add_subplot(gs[0, 1])
ax.text(-0.135, 1.045, "b", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top")
styles = [("ATP synthase", OK["vermillion"], "-", 2.0, 3),
          ("coenzyme Q10 (Complex III)", OK["blue"], "-", 2.0, 3),
          ("NAD+ (Complex I)", OK["green"], "-", 2.0, 3),
          ("riboflavin/FAD (FADH2:ubiquinone)", OK["orange"], "-", 2.0, 3),
          ("replete", "black", (0, (5, 2.6)), 1.5, 6)]
for lab, col, ls, lw, z in styles:
    pts = [r for r in sweep if r["individual"] == lab and r["atp"]]
    if not pts: continue
    x = [float(r["cco_fraction"]) * 100 for r in pts]
    y = [float(r["atp"]) for r in pts]
    ax.plot(x, y, color=col, linestyle=ls, linewidth=lw,
            label=SHORT.get(lab, lab), zorder=z, solid_capstyle="round")
h, l = ax.get_legend_handles_labels()
h, l = [h[-1]] + h[:-1], [l[-1]] + l[:-1]
ax.set_xlabel("Complex IV capacity bound (% of realised flux)")
ax.set_ylabel("Attainable ATP flux")
ax.axhline(CEIL, color="black", linewidth=0.7, linestyle=":", zorder=1)
ax.text(0.985, CEIL + 0.7, f"replete ceiling {CEIL:.2f}", transform=ax.get_yaxis_transform(),
        ha="right", fontsize=7.6, color="black")
ax.legend(h, l, frameon=False, fontsize=7.6, loc="lower right", title="limiting node",
          title_fontsize=7.6, handlelength=1.9)
ax.set_title("Relief of the Complex IV bound is piecewise linear\nand plateaus at an "
             "individual-specific ceiling", fontsize=9, pad=7)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig1.png"), dpi=300)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig1.tif"), dpi=300)
print("wrote fig_sunlight1_fig1")

# ---------------------------------------------------------------- Figure 2
order = ["ATP synthase", "coenzyme Q10 (Complex III)", "NAD+ (Complex I)",
         "riboflavin/FAD (FADH2:ubiquinone)", "mitochondrial pyrophosphatase",
         "Complex II (succinate:quinone)"]
R = {r["label"]: r for r in reas}
fig = plt.figure(figsize=(9.6, 4.15))
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.42,
                      left=0.085, right=0.925, top=0.855, bottom=0.30)

ax = fig.add_subplot(gs[0, 0])
ax.text(-0.155, 1.06, "a", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top")
idx = np.arange(len(order)); w = 0.38
cco_d = [float(R[k]["dark_dual_cco"]) for k in order]
nod_l = [float(R[k]["light_dual_node"]) for k in order]
ax.bar(idx - w/2, cco_d, w, color=OK["grey"], edgecolor="black", linewidth=0.6,
       label="Complex IV, dark")
ax.bar(idx + w/2, nod_l, w, color=OK["orange"], edgecolor="black", linewidth=0.6,
       label="cofactor node, relieved")
for i, k in enumerate(order):
    ax.plot([i - w/2], [float(R[k]["light_dual_cco"])], marker="o", ms=5,
            color="white", markeredgecolor="black", markeredgewidth=1.0, zorder=5,
            label="Complex IV, relieved" if i == 0 else None)
ax.set_xticks(idx)
ax.set_xticklabels([SHORT[k] for k in order], rotation=32, ha="right", fontsize=7.8)
ax.set_ylabel("Reduced cost  (ATP per unit bound)")
ax.set_title("The Complex IV dual falls to zero;\nthe cofactor node takes it up", fontsize=9, pad=7)
ax.legend(frameon=False, fontsize=7.5, loc="upper right")
ax.set_ylim(0, max(cco_d + nod_l) * 1.28)

ax = fig.add_subplot(gs[0, 1])
ax.text(-0.30, 1.06, "b", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top")
M = np.zeros((len(order), len(order)))
for i, lim in enumerate(order):
    for j, cor in enumerate(order):
        row = [d for d in dd if d["limited_at"] == lim and d["corrected"] == cor]
        M[i, j] = (float(row[0]["restored"]) + 0.0) if row else np.nan
        if M[i, j] == 0: M[i, j] = 0.0
im = ax.imshow(M, cmap="cividis", aspect="auto")
ax.set_xticks(range(len(order))); ax.set_yticks(range(len(order)))
ax.set_xticklabels([SHORT[k] for k in order], rotation=32, ha="right", fontsize=7.4)
ax.set_yticklabels([SHORT[k] for k in order], fontsize=7.4)
ax.set_xlabel("node corrected", fontsize=8.4); ax.set_ylabel("node limiting", fontsize=8.4)
mx = np.nanmax(M)
for i in range(len(order)):
    for j in range(len(order)):
        ax.text(j, i, f"{abs(M[i, j]):.2f}", ha="center", va="center", fontsize=7.1,
                color="white" if M[i, j] < mx * 0.55 else "black")
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.035)
cb.set_label("ATP restored", fontsize=8, labelpad=2)
cb.ax.tick_params(labelsize=7.2)
ax.set_title("Double dissociation: only the identified\nnode restores the response", fontsize=9, pad=7)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig2.png"), dpi=300)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig2.tif"), dpi=300)
print("wrote fig_sunlight1_fig2")
