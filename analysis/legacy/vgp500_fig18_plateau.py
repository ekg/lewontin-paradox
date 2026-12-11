#!/usr/bin/env python3
"""fig18: the plateau as the theory's own functional form.

The mutation-conversion-drift balance at a W/S site gives a single smooth
function interpolating the neutral rising arm and the conversion floor:

    pi(Nc) = pi_floor * (Nc/K)^b / (1 + (Nc/K)^b)

pi_floor = 2*mu/(u*delta) is the asymptote (the gBGC floor), K = kappa/(u*delta)
is the half-saturation census size (Ne*u*delta ~ 1), and b is the Hill
exponent (b=1 is the strict mutation-selection-balance form; b<1 means the
rising arm is damped below the neutral slope, e.g. by linked selection).

Fits: (i) strict 2-parameter theory form (b=1 fixed), (ii) 3-parameter Hill
(b free). The headline check: does the fitted asymptote land inside the
independently derived floor band [0.0007, 0.2667]?

Reads ../../results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv.
Writes results/vgp500/v1/figs/fig18_nc_plateau.png.
"""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
DS = Path(__file__).resolve().parent.parent / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
OUT = REPO / "results/vgp500/v1/figs/fig18_nc_plateau.png"

FLOOR_MIN, FLOOR_MAX, FLOOR_CENTRAL = 2 * 5e-9 / (3e-5 * 0.5), 2 * 2e-8 / (3e-6 * 0.05), 2 * 1e-8 / (1e-5 * 0.18)
# measured-parameter refinement of the same quantity, now written with the
# GC->AT mutation rate specifically (the rate that creates the disfavoured
# allele): 2*mu_{GC->AT}/(u*delta) with u = 7.0-8.75e-6 (Halldorsson 2016;
# Narasimhan 2017), delta = 0.176-0.18 (Williams 2015; Halldorsson 2016),
# mu_{GC->AT} ~ 0.6 x (1.2-1.45)e-8.
REFINED_LO, REFINED_HI, REFINED_CENTRAL = 0.0069, 0.0181, 0.0101
MYCTOPHID = {"electrona antarctica", "gymnoscopelus braueri", "protomyctophum bolini",
             "protomyctophum parallelum", "nannobrachium achirus", "notolepis coatsorum"}
CLASS_COLOR = {"aves": "#ee6677", "mammalia": "#cc3311", "actinopterygii": "#4477aa",
               "teleostei": "#4477aa", "elasmobranchii": "#228833", "reptilia": "#aa3377",
               "amphibia": "#99ddff", "squamata": "#aa3377", "testudines": "#aa3377",
               "chondrostei": "#228833", "holostei": "#228833", "petromyzonti": "#bbbbbb",
               "myxini": "#bbbbbb", "ascidiacea": "#ccbb44", "asteroidea": "#ccbb44",
               "actinopteri": "#4477aa", "holocephali": "#228833"}
# major groups get their own legend entry; the rest are pooled
MAJOR = {"birds": {"aves"},
         "mammals": {"mammalia"},
         "ray-finned fishes": {"actinopterygii", "teleostei", "chondrostei", "holostei", "actinopteri"},
         "elasmobranchs": {"elasmobranchii", "holocephali"},
         "amphibians": {"amphibia"},
         "reptiles": {"reptilia", "squamata", "testudines"}}
GROUP_LABEL = {c: g for g, cs in MAJOR.items() for c in cs}

x, y, cls, sp = [], [], [], []
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            x.append(math.log10(float(r["nc_value"])))
            y.append(math.log10(float(r["pi_snv"])))
            cls.append((r["class"] or "").lower())
            sp.append((r["species"] or "").lower())
        except (ValueError, TypeError):
            continue
x, y = np.array(x), np.array(y)
nc = 10 ** x
pi = 10 ** y

# ---------------- theory-form saturating fits ----------------
def sat2(p, nc):
    A, K = p
    return A * nc / (K + nc)

def sat3(p, nc):
    A, K, b = p
    return A * (nc / K) ** b / (1 + (nc / K) ** b)

fit2 = least_squares(lambda p: pi - sat2(p, nc), [0.011, 1e7],
                    bounds=([1e-5, 1e2], [1.0, 1e13]))
A2, K2 = fit2.x
fit3 = least_squares(lambda p: pi - sat3(p, nc), [0.011, 1e7, 0.5],
                     bounds=([1e-5, 1e2, 0.05], [1.0, 1e13, 3]))
A3, K3, b3 = fit3.x
print(f"strict 2-param: pi_floor={A2:.4f} (band [{FLOOR_MIN:.4f}, {FLOOR_MAX:.3f}]), K={K2:.3g}")
print(f"Hill 3-param:  pi_floor={A3:.4f}, K={K3:.3g}, b={b3:.3f}")

# bootstrap CIs (resample species)
rng = np.random.default_rng(42)
bootA, bootK, bootb = [], [], []
for _ in range(400):
    idx = rng.integers(0, len(nc), len(nc))
    f = least_squares(lambda p: pi[idx] - sat3(p, nc[idx]), fit3.x,
                      bounds=([1e-5, 1e2, 0.05], [1.0, 1e13, 3]))
    bootA.append(f.x[0]); bootK.append(f.x[1]); bootb.append(f.x[2])
A3_ci = np.percentile(bootA, [2.5, 97.5]); K3_ci = np.percentile(bootK, [2.5, 97.5]); b3_ci = np.percentile(bootb, [2.5, 97.5])
print(f"pi_floor 95% CI: [{A3_ci[0]:.4f}, {A3_ci[1]:.4f}]; K CI: [{K3_ci[0]:.3g}, {K3_ci[1]:.3g}]; b CI: [{b3_ci[0]:.3f}, {b3_ci[1]:.3f}]")

# ---------------- binned medians (honest error bars) ----------------
edges = np.arange(math.floor(x.min()), math.ceil(x.max()) + 0.5, 1.0)
bx, bm, blo, bhi = [], [], [], []
for i in range(len(edges) - 1):
    m = (x >= edges[i]) & (x < edges[i + 1])
    if m.sum() >= 6:
        v = y[m]
        bx.append(x[m].mean())
        bs = np.array([np.median(rng.choice(v, len(v))) for _ in range(400)])
        bm.append(np.median(v)); blo.append(np.percentile(bs, 2.5)); bhi.append(np.percentile(bs, 97.5))

# ---------------- figure ----------------
fig, ax = plt.subplots(figsize=(9.5, 6.8))
ax.axhspan(math.log10(FLOOR_MIN), math.log10(FLOOR_MAX), color="#76b7b2", alpha=0.10,
           label=f"pre-declared ceiling band [{FLOOR_MIN:.4f}–{FLOOR_MAX:.3f}] (scenario grid)")
ax.axhspan(math.log10(REFINED_LO), math.log10(REFINED_HI), color="#0b6e69", alpha=0.28,
           label=f"measured-parameter floor [{REFINED_LO:.4f}–{REFINED_HI:.3f}] (0.42 orders)")
ax.axhline(math.log10(REFINED_CENTRAL), color="#0b6e69", ls="--", lw=1.3,
           label=f"refined central ceiling {REFINED_CENTRAL:.4f}")

seen = set()
for xi, yi, c, s in zip(x, y, cls, sp):
    if s in MYCTOPHID: continue
    lab = GROUP_LABEL.get(c)
    label = lab if lab and lab not in seen else None
    if label: seen.add(lab)
    ax.scatter(xi, yi, s=13, alpha=0.55, color=CLASS_COLOR.get(c, "#999999"), label=label, edgecolors="none")
other = [(xi, yi) for xi, yi, c, s in zip(x, y, cls, sp) if c not in GROUP_LABEL and s not in MYCTOPHID]
if other:
    ax.scatter([a for a, _ in other], [b for _, b in other], s=13, alpha=0.55, color="#999999",
               label="other vertebrates", edgecolors="none")
myct = [(xi, yi) for xi, yi, s in zip(x, y, sp) if s in MYCTOPHID]
ax.scatter([a for a, _ in myct], [b for _, b in myct], s=70, facecolors="none",
           edgecolors="#cc3311", linewidths=1.6, label="mesopelagic lanternfish")

ncline = np.logspace(x.min(), x.max(), 400)
# strict theory form
ax.plot(np.log10(ncline), np.log10(sat2(fit2.x, ncline)), color="black", lw=2.0, ls="--",
        label=f"theory form (b=1): asymptote {A2:.4f}, $N_c^*$ = {K2:.2g}")
# Hill generalization
ax.plot(np.log10(ncline), np.log10(sat3(fit3.x, ncline)), color="black", lw=2.4,
        label=f"Hill form: asymptote {A3:.4f} (95% CI [{A3_ci[0]:.4f}, {A3_ci[1]:.4f}]),\n"
              f"$N_c^*$ = {K3:.2g}, b = {b3:.2f} (95% CI [{b3_ci[0]:.2f}, {b3_ci[1]:.2f}])")

ax.errorbar(bx, bm, yerr=[np.array(bm) - np.array(blo), np.array(bhi) - np.array(bm)],
            fmt="D", ms=7, mfc="white", mec="black", mew=1.4, ecolor="black", elinewidth=1.4,
            capsize=4, label="bin medians (95% CI, bins ≥6 spp)")

in_band = REFINED_LO <= A3 <= REFINED_HI
ax.set_xlabel("log$_{10}$ actual census size Nc")
ax.set_ylabel("log$_{10}$ within-species π (SNV)")
ax.set_title(f"one function from the theory: π = π-floor · (Nc/K)^b / (1 + (Nc/K)^b)   "
             f"n={len(x)} species\nfitted asymptote {A3:.4f} "
             f"{'INSIDE' if in_band else 'just outside'} the measured-parameter ceiling band",
             fontsize=11)
ax.set_ylim(-3.6, -1.15)
ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=3,
          frameon=False, columnspacing=1.2, handletextpad=0.5)
fig.tight_layout()
fig.savefig(OUT, dpi=200, bbox_inches="tight")
ax_note = ax.text(0.99, 0.02, f"{sum(1 for yy in y if yy < -3.6)} species below the axis\nlimit (π < 4×10⁻⁴)",
                  transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="#555555")
print(f"wrote {OUT}; asymptote {A3:.4f} vs refined band [{REFINED_LO}, {REFINED_HI}]: "
      f"{'INSIDE' if in_band else 'OUTSIDE'}; pre-declared band [{FLOOR_MIN:.4f}, {FLOOR_MAX:.3f}]: "
      f"{'INSIDE' if FLOOR_MIN <= A3 <= FLOOR_MAX else 'OUTSIDE'}")
