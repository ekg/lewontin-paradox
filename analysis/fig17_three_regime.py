#!/usr/bin/env python3
"""fig17: the three-regime canvas, single panel.

One (log10 Ne, log10 pi) space with everything on it: the vertebrate
cloud (from the in-repo swdef dataset, Ne = pi/(4mu)), the ceiling dashed
line at 2mu/(u*delta) ~ 0.011, drosophilid literature anchors in the
gBGC-disengaged band, yeast within-individual values in the drift regime,
and Anopheles coluzzii at the boundary. Regime regions shaded and labelled.
"""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
DS = REPO / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
OUT = REPO / "results/vgp500/v1/figs/fig17_anchor_panel.png"

MU = 1e-8
CEILING = 0.0071  # mu/(u*delta) central: 1e-8/(7.875e-6*0.178)

# regime boundaries (in log10 Ne)
DRIFT_MAX = 6.5       # yeast sits below this
DISENGAGED_MAX = 8.0  # drosophilids sit below this

# anchors (literature + our own measurements)
drosophilids = [("D. melanogaster", 6.0, 0.006), ("D. simulans", 6.1, 0.004),
                ("D. delanei", 6.0, 0.004)]
anopheles = [("A. coluzzii (ours)", 6.5, 0.0113), ("A. gambiae (lit.)", 6.5, 0.014)]
yeast = [("S. cerevisiae (ours)", 7.0, 0.0014)]

# vertebrate cloud
verts = []
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            pi = float(r["pi_snv"]); nc = float(r["nc_value"])
        except (ValueError, TypeError):
            continue
        if pi > 0 and nc > 0:
            c = (r["class"] or "").split()[0]
            verts.append((c, math.log10(nc), math.log10(pi/(4*MU))))

CLASS_COLORS = {"Mammalia": "#d7191c", "Aves": "#fdae61", "Fishes": "#2b83ba",
                "Reptilia": "#7b3294", "Amphibia": "#008837", "Other": "#999999"}
cls = {}
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        cls[r["species"]] = (r["class"] or "").split()[0]

fig, ax = plt.subplots(figsize=(10, 7))

# regime shading
ax.axvspan(4, DRIFT_MAX, color="#f2f2f2", alpha=0.6, zorder=0)
ax.axvspan(DRIFT_MAX, DISENGAGED_MAX, color="#e8f4f8", alpha=0.6, zorder=0)
ax.axvspan(DISENGAGED_MAX, 15, color="#d9f2d9", alpha=0.6, zorder=0)
ax.text(5.6, -2.8, "drift regime\n(conversion disengaged\nbelow the low-Ne crossover)", fontsize=8, color="#555555", ha="left")
ax.text(5.9, -1.6, "gBGC-disengaged\n(Ne*u*delta << 1)", fontsize=8, color="#555555", ha="left")
ax.text(6.9, -1.6, "conversion-saturated\n(at the ceiling)", fontsize=8, color="#555555", ha="left")

# the ceiling
ax.axhline(math.log10(CEILING), color="#76b7b2", ls="--", lw=1.5)
ax.text(7.45, math.log10(CEILING)-0.14, "ceiling μ/(uδ) ≈ 0.0071", fontsize=8, color="#76b7b2", ha="right")

# vertebrate cloud
for c, log_nc, log_pi in verts:
    col = CLASS_COLORS.get(c, "#999999")
    ax.scatter(log_nc, log_pi, s=12, alpha=0.5, color=col, edgecolors="none", zorder=2)

# anchors
for i, (name, ne, pi) in enumerate(drosophilids):
    ax.scatter(ne, math.log10(pi), s=60, color="#2b83ba", zorder=3)
    ax.annotate(name, (ne, math.log10(pi)), textcoords="offset points", xytext=(6 + i*14, 4 + i*7), fontsize=8)
for i, (name, ne, pi) in enumerate(anopheles):
    ax.scatter(ne, math.log10(pi), s=60, color="#fdae61", zorder=3)
    ax.annotate(name, (ne, math.log10(pi)), textcoords="offset points", xytext=(6 + i*16, 4 + i*8), fontsize=8)
for i, (name, ne, pi) in enumerate(yeast):
    ax.scatter(ne, math.log10(pi), s=60, color="#d7191c", zorder=3)
    ax.annotate(name, (ne, math.log10(pi)), textcoords="offset points", xytext=(6 + i*18, 4 + i*9), fontsize=8)

ax.set_xlabel("log₁₀ Nₑ")
ax.set_ylabel("log₁₀ π")
ax.set_xlim(5.5, 7.5); ax.set_ylim(-3.0, -1.5)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print(f"wrote {OUT}")
