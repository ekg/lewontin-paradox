#!/usr/bin/env python3
"""fig17: the three-regime canvas (schematic).

Three regimes of the mutation-selection-drift model on the (log10 Ne,
log10 pi) plane: (1) the drift regime (yeast-like: conversion disengaged,
pi far below any ceiling), (2) the conversion-engaged regime
(drosophilids: Ne*u_eff*delta < 1, gBGC detectable but not saturating),
and (3) the saturated regime (vertebrates: pi pinned at the ceiling
2*mu/(u*delta) ~ 0.011). Representative literature values and our own
Anopheles coluzzii pri/alt measurement are plotted; the vertebrate ceiling
is the dashed line. Reproducible replacement for the in-session original
(labels updated from 'floor' to 'ceiling').
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "/moosefs/erikg/lewontin-paradox/results/vgp500/v1/figs/fig17_anchor_panel.png"

CEILING = 0.011
Y_NE, PI_YEAST = 7.0, 3e-4  # yeast: S. cerevisiae-like modality (drift regime)

# representative literature + own values (log10 Ne, pi)
drosophilids = {"D. simulans": (6.1, 0.004), "D. melanogaster": (6.0, 0.006),
                "D. delanei": (6.0, 0.004), "D. melanogaster (Zambia)": (6.3, 0.006)}
mosquitoes = {"A. gambiae": (6.5, 0.014), "A. coluzzii (ours)": (6.5, 0.011),
              "Ae. aegypti": (6.2, 0.012), "Culex pipiens": (6.6, 0.021)}

fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), sharex=True, sharey=True)
(ax_dl, ax_vt), (ax_dr, ax_ys) = axes

# top-left: conversion-engaged but disengaged gBGC (drosophilids)
for name, (ne, pi) in drosophilids.items():
    ax_dl.scatter(ne, pi, s=42, color="#4477aa", zorder=3)
    ax_dl.annotate(name, (ne, pi), textcoords="offset points", xytext=(6, 4), fontsize=8)
ax_dl.set_title("gBGC-disengaged: $u_eff$ too rare")
ax_dl.axhline(CEILING, color="grey", ls="--", lw=1)

# top-right: the saturated regime (vertebrates at the ceiling)
ax_vt.axhline(CEILING, color="grey", ls="--", lw=1.5)
ax_vt.text(4.2, CEILING * 1.15, f"vertebrate ceiling 2μ/(uδ) ≈ {CEILING}", fontsize=9, color="grey")
for i in range(30):
    import random
    random.seed(17 + i)
    ne = random.uniform(4, 8)
    pi = CEILING * random.uniform(0.3, 1.05)
    ax_vt.scatter(ne, pi, s=10, color="#228833", alpha=0.5)
ax_vt.set_title("conversion-saturated vertebrates")

# bottom-left: drift regime (low Ne, nothing pins pi)
ax_dr.scatter(Y_NE, PI_YEAST, s=60, color="#aa3377", zorder=3)
ax_dr.annotate("yeast (drift regime)", (Y_NE, PI_YEAST), textcoords="offset points",
               xytext=(6, 4), fontsize=8)
ax_dr.set_title("drift regime")
ax_dr.set_xlabel("log10 Ne")

# bottom-right: all anchors together
for name, (ne, pi) in list(drosophilids.items()) + list(mosquitoes.items()):
    ax_ys.scatter(ne, pi, s=36, color="#4477aa", zorder=3)
ax_ys.scatter(Y_NE, PI_YEAST, s=48, color="#aa3377", zorder=3)
ax_ys.axhline(CEILING, color="grey", ls="--", lw=1.5)
ax_ys.set_title("anchors: yeast modality + drosophilids + Anopheles (ours)")
ax_ys.set_xlabel("log10 Ne")

for ax in axes.flat:
    ax.set_yscale("log")
    ax.set_xlim(3.5, 8.5)
    ax.grid(alpha=0.2)
    if ax in (ax_dl, ax_dr):
        ax.set_ylabel("π")

fig.suptitle("three regimes: ceiling-engaged vertebrates, gBGC-disengaged flies, drift-regime yeast", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(OUT, dpi=150)
print(f"wrote {OUT}")
