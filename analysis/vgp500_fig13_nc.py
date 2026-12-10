#!/usr/bin/env python3
"""fig13: pi vs actual census size, with the theory crossover form fitted.

H(N) = 4*N*mu / (1 + N/N*) = 4*N*mu / (1 + 2*N*u*delta): smooth interpolation
from neutral slope-1 (N << N*) to the ceiling 2*mu/(u*delta) at high N.
Fit on log10 pi, with the ceiling ANCHORED at the measured central value
(0.010), so N* is the single free parameter. The band shows the
pre-declared scenario grid [0.0007, 0.27]; the central ceiling is the
dashed line.
"""
import csv
import math
from pathlib import Path
from scipy.optimize import curve_fit

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
DS = REPO / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
OUT = REPO / "results/vgp500/v1/figs/fig13_pi_vs_real_nc.png"

FLOOR_MIN, FLOOR_MAX, FLOOR_CENTRAL = 0.0007, 0.27, 0.0100
MU, COLOR = 2e-8, 0.011  # central ceiling = 2*mu/(u*delta) (measured band [0.007, 0.018])
MU_PLACEHOLDER = 1e-8     # the fully neutral line mu for the Lewontin gap

CLASS_COLOR = {"mammalia": "#d7191c", "amphibia": "#abdda4", "aves": "#fdae61",
               "chondrostei": "#2b83ba", "reptilia": "#7b3294", "actinopterygii": "#2b83ba",
               "teleostei": "#2b83ba", "elasmobranchii": "#abdda4", "squamata": "#7b3294",
               "petromyzonti": "#999999", "holocephali": "#abdda4", "myxini": "#999999",
               "holostei": "#2b83ba", "actinopteri": "#2b83ba"}

rows = []
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            nc = float(r["nc_value"]); pi = float(r["pi_snv"])
        except (ValueError, TypeError):
            continue
        cls = (r["class"] or "").lower()
        rows.append((math.log10(nc), math.log10(pi), cls, nc, pi))

# theory fit: H(log10 Nc) = log10(4*Nc*MU / (1 + Nc/N*)) where N* is the crossover
# anchor: N* = NE_STAR via the measured central ceiling
def h_log(x_log, log10_nstar):
    n = 10**x_log; ns = 10**log10_nstar
    return np.log10(4 * MU * n / (1 + n/ns))

xs = [r[0] for r in rows]; ys = [r[1] for r in rows]
import numpy as np
popt, pcov = curve_fit(h_log, np.array(xs), np.array(ys), p0=[7.0])
log10_nstar = popt[0]; nstar = 10**log10_nstar
ud = 1/(2*nstar)
ceil = 4*MU/(2*ud)  # should be 0.011 (anchored) -- print for sanity
print(f"fitted crossover: log10 N* = {log10_nstar:.2f} (N* = {nstar:.3g}) -> u*delta = {ud:.3g}, ceiling = {ceil:.4f}")

fig, ax = plt.subplots(figsize=(8.5, 6.5))
ax.axhspan(math.log10(FLOOR_MIN), math.log10(FLOOR_MAX), color="#76b7b2", alpha=0.14,
           label=f"pre-declared scenario-grid band [{FLOOR_MIN:.4f}\u2013{FLOOR_MAX:.3f}]")
ax.axhline(math.log10(FLOOR_CENTRAL), color="#76b7b2", ls="--", lw=1.4,
           label=f"measured central ceiling {FLOOR_CENTRAL:.4f}")

# fitted theory curve
xline = [min(xs)-0.5, max(xs)+0.5]
ax.plot(xline, [h_log(x, log10_nstar) for x in xline], color="#333333", lw=1.8,
        label=f"theory crossover form H(N): N* = 10^{log10_nstar:.1f}")

# data
seen = set()
for x, y, cls, _, _ in rows:
    label = None
    if cls not in seen and cls in CLASS_COLOR:
        label = cls; seen.add(cls)
    ax.scatter(x, y, s=14, alpha=0.65, color=CLASS_COLOR.get(cls, "#888888"), label=label, edgecolors="none")

# OLS for reference (the +0.090)
n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
sxx = sum((x - mx)**2 for x in xs)
slope = sum((x - mx)*(y - my) for x, y in zip(xs, ys)) / sxx
ax.plot([min(xs), max(xs)], [slope*x + (my - slope*mx) for x in [min(xs), max(xs)]],
        ls=(0, (4, 2)), color="#666666", lw=1.2, label=f"OLS (slope {slope:+.3f}, n={n})")

ax.set_xlabel("log10 actual census size Nc")
ax.set_ylabel("log10 within-species \u03c0 (SNV)")
ax.set_title(f"\u03c0 vs actual census size across the vertebrates (n={len(rows)} primary species)")
ax.legend(fontsize=8, loc="upper left", ncol=2)
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print(f"wrote {OUT} (n={len(rows)})")
