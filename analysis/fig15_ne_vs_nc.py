#!/usr/bin/env python3
# fig15: derived Ne (GC-conserving) vs actual census size — the compression,
# measured. Promoted from the supplement to the main text (operator request).
#
# The point of this figure: Ne_gc = pi_gccons/(4 mu) spans only 1.6 orders
# while census spans 11.2 (Spearman rho = 0.44, slope 0.087 Ne-decades per
# census-decade, n = 258). The census tail (pelagic fishes at Nc ~ 1e10-1e13)
# piles at the TOP of the Ne range, indistinguishable from a house sparrow.
# This is the plateau seen from the derived side, and it motivates the
# census axis for every pi-response in the paper.
#
# IMPORTANT (axis-legitimacy note for the caption): Ne_gc is a monotone
# transform of the same polymorphism data as pi — it is NOT an independent
# demographic variable, and it must never serve as an x axis for pi-derived
# responses. It IS the theory-native axis for substitution-level responses
# (gamma = 4 Ne u delta), which is why fig20 keeps a Ne-axis panel.
#
# Sources: results/vgp500/v1/ne_gccons_swdef.tsv (Ne_gc),
#          results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv (census, class)
from pathlib import Path
import csv
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
NE  = REPO / "results/vgp500/v1/ne_gccons_swdef.tsv"
DS  = REPO / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
OUT = REPO / "results/vgp500/v1/figs/fig15_ne_vs_nc.png"

def key_of(s):
    w = s.lower().replace("(", " ").replace(")", " ").replace("_", " ").split()
    return w[0] + "_" + w[1] if len(w) >= 2 else None

cls, nc = {}, {}
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        k = key_of(r["species"])
        if not k: continue
        cls[k] = (r["class"] or "").lower()
        try: nc[k] = float(r["nc_value"])
        except (ValueError, TypeError): pass

FISH = {"actinopterygii","teleostei","chondrostei","holostei","actinopteri","elasmobranchii","holocephali","myxini","petromyzonti"}
POOL = {"mammalia": "Mammalia", "aves": "Aves", "reptilia": "Reptilia", "amphibia": "Amphibia"}
def clade_of(k):
    c = cls.get(k, "")
    if c in FISH: return "Fishes"
    return POOL.get(c, "Other")
COLORS = {"Fishes": "#2b83ba", "Mammalia": "#d7191c", "Aves": "#fdae61",
          "Reptilia": "#7b3294", "Amphibia": "#008837", "Other": "#999999"}

rows = []
with open(NE) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        k = key_of(r["key"])
        if k not in nc: continue
        try:
            ne = float(r["Ne_gc"])
        except (ValueError, TypeError):
            continue
        if ne <= 0 or nc[k] <= 0: continue
        rows.append((k, math.log10(nc[k]), math.log10(ne), clade_of(k)))

n = len(rows)
lnc = [r[1] for r in rows]; lne = [r[2] for r in rows]
rho = sum((a - sum(lnc)/n) * (b - sum(lne)/n) for a, b in zip(lnc, lne)) / \
      math.sqrt(sum((a - sum(lnc)/n)**2 for a in lnc) * sum((b - sum(lne)/n)**2 for b in lne))
sxx = sum((x - sum(lnc)/n)**2 for x in lnc)
slope = sum((x - sum(lnc)/n) * (y - sum(lne)/n) for x, y in zip(lnc, lne)) / sxx

fig, ax = plt.subplots(figsize=(8.6, 6.0))
for cl in ["Fishes", "Mammalia", "Aves", "Reptilia", "Amphibia", "Other"]:
    pts = [(r[1], r[2]) for r in rows if r[3] == cl]
    if not pts: continue
    ax.scatter(*zip(*pts), s=15, alpha=0.6, color=COLORS[cl],
               label=f"{cl} ({len(pts)})", edgecolors="none")
lims = [min(lnc + lne), max(lnc + lne)]
ax.plot(lims, lims, color="black", ls="--", lw=1.2, label="Nₑ = N_c")
for name in ["Electrona antarctica", "gymnoscopelus braueri", "Sprattus sprattus",
             "Passer domesticus", "Mantella aurantiaca"]:
    for r in rows:
        if r[0].startswith(name.split()[0]) and name.split()[1] in r[0]:
            ax.annotate(name.split()[0], xy=(r[1], r[2]), xytext=(4, -3),
                        textcoords="offset points", fontsize=7.5)
ax.set_xlabel("log₁₀ actual census size N_c")
ax.set_ylabel("log₁₀ derived Nₑ (from GC-conserving π, μ = 2×10⁻⁸)")
ax.set_title(f"Derived Nₑ vs census: {max(lne)-min(lne):.1f} orders vs {max(lnc)-min(lnc):.1f} orders\n"
             f"Spearman ρ = {rho:.2f}, slope {slope:.2f} Nₑ-decades per census-decade, n = {n}")
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"wrote {OUT}; rho={rho:.3f} slope={slope:.3f} n={n}")
print(f"Ne spans {max(lne)-min(lne):.2f} orders; Nc spans {max(lnc)-min(lnc):.2f} orders")
