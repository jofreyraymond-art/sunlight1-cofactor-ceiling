#!/usr/bin/env python3
"""Figures 3 and 4 for Sunlight-1, from sunlight1_titration.py / sunlight1_population.py."""
import csv, json, os, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OK = {"orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442",
      "blue": "#0072B2", "vermillion": "#D55E00", "purple": "#CC79A7", "grey": "#7F7F7F"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.linewidth": 0.9,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300})
def rd(n):
    with open(os.path.join(HERE, n)) as fh: return list(csv.DictReader(fh))
tit = rd("sunlight1_titration.csv")
pop = rd("sunlight1_population.csv")
meta = json.load(open(os.path.join(HERE, "sunlight1_population.json")))
THRESH, FULL = meta["threshold"], meta["replete_response"]
COL = {"ATP synthase": OK["vermillion"], "coenzyme Q10": OK["blue"],
       "NAD+": OK["green"], "riboflavin/FAD": OK["orange"]}
LAB = {"NAD+": "NAD$^+$"}

# ---------------- Figure 3
fig, ax = plt.subplots(figsize=(5.5, 4.0))
fig.subplots_adjust(left=0.135, right=0.975, top=0.865, bottom=0.145)
for node in ["ATP synthase", "coenzyme Q10", "NAD+", "riboflavin/FAD"]:
    pts = sorted([r for r in tit if r["label"] == node], key=lambda r: float(r["capacity_fraction"]))
    ax.plot([float(r["capacity_fraction"]) * 100 for r in pts],
            [float(r["response"]) for r in pts], "-o", ms=3.2, color=COL[node],
            linewidth=1.9, label=LAB.get(node, node), zorder=3)
ax.axhline(FULL, color="black", linestyle=":", linewidth=0.8, zorder=1)
ax.text(0.99, FULL + 0.55, f"replete response {FULL:.2f}", transform=ax.get_yaxis_transform(),
        ha="right", fontsize=7.6)
ax.axhline(0, color="black", linewidth=0.7, zorder=1)
ax.set_xlabel("capacity of the titrated node (% of replete)")
ax.set_ylabel("response to relief  (ΔATP)")
ax.set_title("A single node sets the ceiling on the response:\ncofactor-specific threshold, then saturation",
             fontsize=9.5, pad=8)
ax.legend(frameon=False, fontsize=8, loc="lower right", title="node titrated", title_fontsize=8)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig3.png"), dpi=300)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig3.tif"), dpi=300)
print("wrote fig_sunlight1_fig3")

# ---------------- Figure 4
fig = plt.figure(figsize=(9.4, 4.0))
gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.33,
                      left=0.075, right=0.98, top=0.855, bottom=0.155)
ax = fig.add_subplot(gs[0, 0])
ax.text(-0.115, 1.06, "a", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top")
for node in COL:
    pts = [r for r in pop if r["primary_node"] == node]
    ax.scatter([float(r["primary_capacity"]) * 100 for r in pts],
               [float(r["response"]) for r in pts], s=26, color=COL[node],
               edgecolor="black", linewidth=0.45, label=LAB.get(node, node), zorder=3)
ax.axhline(THRESH, color="black", linestyle="--", linewidth=1.0, zorder=2)
ax.text(0.015, THRESH + 0.5, f"responder threshold {THRESH:.2f}",
        transform=ax.get_yaxis_transform(), fontsize=7.6)
ax.set_xlabel("capacity of the individual's limiting node (% of replete)")
ax.set_ylabel("response to relief  (ΔATP)")
ax.set_title("Predicted non-responders are node-limited,\nnot intrinsically unresponsive", fontsize=9.5, pad=8)
ax.legend(frameon=False, fontsize=7.8, loc="lower right", title="limiting node", title_fontsize=7.8)

ax = fig.add_subplot(gs[0, 1])
ax.text(-0.24, 1.06, "b", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top")
nr = [r for r in pop if r["responder"] == "False"]
base = st.mean(float(r["response"]) for r in nr)
mat = st.mean(float(r["rescue_matched"]) for r in nr)
unr = st.mean(float(r["rescue_unrelated"]) for r in nr)
bars = [("no rescue", base, OK["grey"]), ("correct the\nidentified node", mat, OK["green"]),
        ("correct an\nunrelated node", unr, OK["purple"])]
ax.bar(range(3), [b[1] for b in bars], 0.62, color=[b[2] for b in bars],
       edgecolor="black", linewidth=0.7, zorder=3)
for i, b in enumerate(bars):
    ax.text(i, b[1] + 0.45, f"{b[1]:.2f}", ha="center", fontsize=8.4, fontweight="bold")
ax.axhline(THRESH, color="black", linestyle="--", linewidth=1.0, zorder=2)
ax.text(2.48, THRESH + 0.35, "responder\nthreshold", ha="right", fontsize=7.4, linespacing=1.2)
ax.set_xticks(range(3)); ax.set_xticklabels([b[0] for b in bars], fontsize=8)
ax.set_ylabel("response to relief  (ΔATP)")
ax.set_ylim(0, max(THRESH, mat) * 1.28)
ax.set_title(f"Rescue is node-specific\n(n = {len(nr)} predicted non-responders)", fontsize=9.5, pad=8)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig4.png"), dpi=300)
fig.savefig(os.path.join(HERE, "fig_sunlight1_fig4.tif"), dpi=300)
print("wrote fig_sunlight1_fig4")
print(f"non-responders {len(nr)}  base {base:.3f}  matched {mat:.3f}  unrelated {unr:.3f}")
