#!/usr/bin/env python3
"""fig_deficit: the neutrality deficit — how far below the plateau is each
species?

The operator-directed companion to the limit fit (analysis/limit_fit.R):
the plateau stops being a negative space ("nobody above the line") and
becomes a positive per-species measurement ("everyone has a distance").

Panel A: the ranking. Every screened species (n = 191) as one point,
    ordered by realized fraction of the pre-declared limit
    (L = 0.0187, zero exclusions, frozen in limit_fit.R). The frontier
    species (Spea, Mantella, Peromyscus, Sardina, ...) top the ranking;
    the tail is the selection/demography/structure deficit.
Panel B: the deficit is structured, not uniform: plateau-deficit
    (-log10(pi/L), log units below the limit) against log10 census size.
    Small-census species sit farthest below (Spearman rho = -0.39):
    the compressor pulls high-census species UP toward the plateau.
    Two annotated contrasts: the same species' deficit from CENSUS
    neutrality (-log10(pi / (4*Nc*mu)), mu = 1e-8) — orders of magnitude
    larger — the plateau-deficit is what needs explaining, not the
    census gap.

Deficit = selection + demography + structure + census error (the
Charlesworth & Jensen catalog); mu-variation sensitivity in
sign_structure.R. Sources: swdef_audit/deficit_ranking.tsv,
dataset (census, class), limit fit (L_TOT). Colors: ColorBrewer Spectral.
"""
from pathlib import Path
import csv
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
DEF = REPO / "results/vgp500/v1/swdef_audit/deficit_ranking.tsv"
OUT = REPO / "results/vgp500/v1/figs/fig_deficit_ranking.png"
L = 0.0187

rows = []
with open(DEF) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        rows.append(dict(sp=r["species"], cl=(r["class"] or "").lower(),
                        nc=float(r["nc"]), pi=float(r["pi_total"]),
                        frac=float(r["realized_frac"]), deficit=float(r["deficit"])))
FISH = {"actinopterygii","teleostei","chondrostei","holostei","actinopteri","elasmobranchii"}
POOL = {"mammalia": "Mammalia", "aves": "Aves", "reptilia": "Reptilia", "amphibia": "Amphibia"}
def clade_of(c):
    return "Fishes" if c in FISH else POOL.get(c, "Other")
COLORS = {"Fishes": "#2b83ba", "Mammalia": "#d7191c", "Aves": "#fdae61",
          "Reptilia": "#7b3294", "Amphibia": "#008837", "Other": "#999999"}
for r in rows:
    r["clade"] = clade_of(r["cl"])

MU = 1e-8
fig, (axA, axB) = plt.subplots(1, 2, figsize=(13.5, 5.6))

# ---- Panel A: the ranking ----
for cl in ["Fishes", "Mammalia", "Aves", "Reptilia", "Amphibia", "Other"]:
    pts = [(i + 1, r["frac"]) for i, r in enumerate(rows) if r["clade"] == cl]
    if not pts: continue
    axA.scatter(*zip(*pts), s=13, alpha=0.65, color=COLORS[cl],
                label=f"{cl} ({len(pts)})", edgecolors="none")
for i in range(10):
    axA.annotate(rows[i]["sp"].split()[0], xy=(i + 1, rows[i]["frac"]),
                 xytext=(3, 5), textcoords="offset points", fontsize=7.5)
axA.set_yscale("log")
axA.set_xlabel("species rank (closest to the plateau at rank 1)")
axA.set_ylabel("realized fraction of the limit  π / L   (L = 0.0187)")
axA.set_title(f"A.  The neutrality-deficit ranking (n = {len(rows)} screened species)")
axA.legend(fontsize=7.5, loc="lower left")
axA.axhline(1.0, color="black", ls=":", lw=1)

# ---- Panel B: deficit structure vs census ----
xs = [math.log10(r["nc"]) for r in rows]
ys = [r["deficit"] for r in rows]
for cl in ["Fishes", "Mammalia", "Aves", "Reptilia", "Amphibia", "Other"]:
    pts = [(math.log10(r["nc"]), r["deficit"]) for r in rows if r["clade"] == cl]
    if not pts: continue
    axB.scatter(*zip(*pts), s=13, alpha=0.65, color=COLORS[cl],
                edgecolors="none", label=cl)
n_ = len(rows); mx = sum(xs)/n_; my = sum(ys)/n_
sxx = sum((x-mx)**2 for x in xs)
if sxx > 0:
    slope = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sxx
    icpt = my - slope*mx
    xl = [min(xs), max(xs)]
    axB.plot(xl, [slope*x+icpt for x in xl], color="black", lw=1.6)
def spearman(a, b):
    ra = {v: i for i, v in enumerate(sorted(a))}; rb = {v: i for i, v in enumerate(sorted(b))}
    pa = [ra[v] for v in a]; pb = [rb[v] for v in b]
    m = len(a); ma = sum(pa)/m; mb = sum(pb)/m
    num = sum((x-ma)*(y-mb) for x, y in zip(pa, pb))
    den = math.sqrt(sum((x-ma)**2 for x in pa) * sum((y-mb)**2 for y in pb))
    return num/den
rho = spearman(xs, ys)
axB.annotate(f"Spearman ρ(deficit, log₁₀ $N_c$) = {rho:.2f}\nsmall-census species sit farthest below",
             xy=(0.03, 0.06), xycoords="axes fraction", fontsize=9)
for name in ["Electrona antarctica", "Sardina pilchardus", "Mantella aurantiaca"]:
    for r in rows:
        if r["sp"].startswith(name.split()[0]) and name.split()[1] in r["sp"]:
            dc = -math.log10(r["pi"] / (4 * r["nc"] * MU))
            axB.annotate(f"{name.split()[0]}:\n{r['deficit']:.2f} below plateau\n{dc:.1f} below census-neutral",
                         xy=(math.log10(r["nc"]), r["deficit"]), xytext=(8, 14),
                         textcoords="offset points", fontsize=7,
                         arrowprops=dict(arrowstyle="-", lw=0.6, color="grey"))
axB.set_xlabel("log₁₀ actual census size $N_c$")
axB.set_ylabel("deficit from the plateau  −log₁₀(π / L)  (log units)")
axB.set_title("B.  The deficit is structured: falls with census size")
fig.suptitle("Every species has a metric: how far below the neutral-plus-gBGC plateau it sits", y=1.00, fontsize=12)
fig.tight_layout()
fig.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"wrote {OUT}")
print(f"n={n_}; spearman(deficit, log10 Nc)={rho:.3f}")
