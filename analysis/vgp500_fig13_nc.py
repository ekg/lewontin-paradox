#!/usr/bin/env python3
"""fig13: pi vs actual census size (Nc) for the primary set with global Nc.

Reads results/vgp500/v1/analysis_dataset_primary.tsv (nc_value column from
nc_master.tsv, global entries only) and renders the real-Nc axis with the
saturation band. Reproducible replacement for the in-session original.
"""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
DS = Path(__file__).resolve().parent.parent / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
OUT = REPO / "results/vgp500/v1/figs/fig13_pi_vs_real_nc.png"

FLOOR_MIN, FLOOR_MAX, FLOOR_CENTRAL = 2 * 5e-9 / (3e-5 * 0.5), 2 * 2e-8 / (3e-6 * 0.05), 2 * 1e-8 / (1e-5 * 0.18)
MYCTOPHID = {"electrona antarctica", "gymnoscopelus braueri", "protomyctophum bolini",
             "protomyctophum parallelum", "nannobrachium achirus", "notolepis coatsorum"}
CLASS_COLOR = {"aves": "#ee6677", "mammalia": "#cc3311", "actinopterygii": "#4477aa",
               "teleostei": "#4477aa", "elasmobranchii": "#228833", "reptilia": "#aa3377",
               "amphibia": "#99ddff", "squamata": "#aa3377", "testudines": "#aa3377",
               "chondrostei": "#228833", "holostei": "#228833", "petromyzonti": "#bbbbbb",
               "myxini": "#bbbbbb", "ascidiacea": "#ccbb44", "asteroidea": "#ccbb44",
               "actinopteri": "#4477aa", "holocephali": "#228833"}

rows = []
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            nc = float(r["nc_value"])
            pi = float(r["pi_snv"])
        except (ValueError, TypeError):
            continue
        cls = (r["class"] or "").lower()
        sp = (r["species"] or "").lower()
        rows.append((math.log10(nc), math.log10(pi), cls, sp, nc, pi))

fig, ax = plt.subplots(figsize=(8.5, 6.5))
ax.axhspan(math.log10(FLOOR_MIN), math.log10(FLOOR_MAX), color="#76b7b2", alpha=0.14,
           label=f"saturation band [{FLOOR_MIN:.4f}–{FLOOR_MAX:.3f}]")
ax.axhline(math.log10(FLOOR_CENTRAL), color="#76b7b2", ls="--", lw=1.2,
           label=f"central ceiling {FLOOR_CENTRAL:.4f}")

seen = set()
for x, y, cls, sp, _, _ in rows:
    label = None
    if cls not in seen and cls in CLASS_COLOR:
        label = cls; seen.add(cls)
    ax.scatter(x, y, s=14, alpha=0.65, color=CLASS_COLOR.get(cls, "#888888"),
               label=label, edgecolors="none")
for x, y, cls, sp, _, _ in rows:
    if sp in MYCTOPHID:
        ax.scatter(x, y, s=60, facecolors="none", edgecolors="#cc3311", linewidths=1.4,
                   label="mesopelagic lanternfish" if "lantern" not in " ".join([l.get_label() for l in ax.get_legend_handles_labels()[1]]) else None)

xs = [r[0] for r in rows]; ys = [r[1] for r in rows]
if len(xs) > 2:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    icpt = my - slope * mx
    r2 = (sum((x - mx) * (y - my) for x, y in zip(xs, ys)) ** 2) / (sxx * sum((y - my) ** 2 for y in ys))
    xline = [min(xs), max(xs)]
    ax.plot(xline, [slope * x + icpt for x in xline], "k-", lw=1.2,
            label=f"OLS: slope {slope:+.3f}, $R^2$ {r2:.2f} (n={n})")

# the Lewontin gap: the fully neutral expectation (pi = 4*Nc*mu, slope 1)
neutral_icpt = math.log10(4e-8)
xn = [min(xs), max(xs)]
ax.plot(xn, [x + neutral_icpt for x in xn], ls=(0, (4, 2)), color="#333333", lw=1.6,
        label="expected under full neutrality ($pi = 4 N_c mu$, $mu = 10^{-8}$)")
ax.set_ylim(min(ys) - 0.4, max(xn) + neutral_icpt + 0.4)

ax.set_xlabel("log10 actual census size Nc")
ax.set_ylabel("log10 within-species π (SNV)")
ax.set_title(f"π vs actual census size across the vertebrates (n={len(rows)} primary species)")
ax.legend(fontsize=8, loc="upper left", ncol=2)
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print(f"wrote {OUT} (n={len(rows)})")
