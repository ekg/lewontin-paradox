#!/usr/bin/env python3
"""fig06: the two-speed genome, tested.

Three panels: (A) fast-fringe fraction of aligned sequence vs actual census
size (the two-speed correlation); (B) and (C) the class-mix analysis run
independently on each compartment - GC-changing/GC-conserving ratio against
compartment-specific Ne (from compartment pi_gc/(4mu)) - with the same
species as points and within-clade fits.
Reads the in-repo swdef dataset (nc_value) and the 1 Mb compartment table.
"""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
DS = REPO / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
COMP = REPO / "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
OUT = REPO / "results/vgp500/v1/figs/fig06_two_speed_genome.png"

def key_of(s):
    w = s.lower().replace("(", " ").replace(")", " ").split()
    return w[0] + "_" + w[1] if len(w) >= 2 else None

nc = {}
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            nc[key_of(r["species"])] = float(r["nc_value"])
        except (ValueError, TypeError, KeyError):
            pass

cls = {}
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        cls[key_of(r["species"])] = (r["class"] or "").lower()
FISH = {"actinopterygii","teleostei","chondrostei","holostei","actinopteri","elasmobranchii","holocephali","myxini","petromyzonti"}
def clade_of(k):
    c = cls.get(k, "")
    if c in FISH: return "fish"
    if c in {"reptilia","squamata","testudines"}: return "reptilia"
    return c

rows = []
with open(COMP) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        k = key_of(r["species"])
        if k not in nc: continue
        try:
            f_fringe = float(r["f_fringe"])
            pi_core = float(r["pi_core"]); pi_fringe = float(r["pi_fringe"])
            ratio_core = float(r["ratio_core"]); ratio_fringe = float(r["ratio_fringe"])
        except (ValueError, TypeError):
            continue
        pi_co_core = pi_core / (1 + ratio_core)
        pi_co_fringe = pi_fringe / (1 + ratio_fringe)
        rows.append(dict(k=k, nc=nc[k], clade=clade_of(k),
                         f_fringe=f_fringe,
                         lne_core=math.log10(pi_co_core/(4e-8)) if pi_co_core > 0 else None,
                         lne_fringe=math.log10(pi_co_fringe/(4e-8)) if pi_co_fringe > 0 else None,
                         log_ratio_core=math.log10(ratio_core) if ratio_core > 0 else None,
                         log_ratio_fringe=math.log10(ratio_fringe) if ratio_fringe > 0 else None))

COLORS = {"fish": "#4477aa", "mammalia": "#cc3311", "aves": "#ee6677",
          "reptilia": "#aa3377", "amphibia": "#99ddff", "other": "#999999"}

fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))

# (A) fringe fraction vs Nc
ax = axes[0]
for g in ["fish", "mammalia", "aves", "reptilia", "amphibia"]:
    pts = [(r["nc"], r["f_fringe"]) for r in rows if r["clade"] == g and r["f_fringe"] is not None]
    if not pts: continue
    ax.scatter(*zip(*[(math.log10(n), f) for n, f in pts]), s=14, alpha=0.65,
               color=COLORS[g], label=f"{g} ({len(pts)})", edgecolors="none")
ax.set_xlabel("log10 actual census size Nc"); ax.set_ylabel("fast-fringe fraction of aligned sequence")
ax.set_title("(A) two-speed: fringe fraction falls with census size")

# (B) core, (C) fringe: class ratio vs compartment Ne
for ax, comp, tag in ((axes[1], "core", "B"), (axes[2], "fringe", "C")):
    for g in ["fish", "mammalia", "aves"]:
        pts = [(r[f"lne_{comp}"], r[f"log_ratio_{comp}"]) for r in rows
               if r["clade"] == g and r[f"lne_{comp}"] is not None and r[f"log_ratio_{comp}"] is not None]
        if len(pts) < 5: continue
        xs, ys = zip(*pts)
        ax.scatter(xs, ys, s=14, alpha=0.65, color=COLORS[g], label=f"{g} ({len(pts)})", edgecolors="none")
        # within-clade OLS fit
        n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
        sxx = sum((x-mx)**2 for x in xs)
        if sxx > 0:
            slope = sum((x-mx)*(y-my) for x,y in zip(xs,ys)) / sxx
            icpt = my - slope*mx
            xline = [min(xs), max(xs)]
            ax.plot(xline, [slope*x+icpt for x in xline], lw=1.8, color=COLORS[g])
    ax.set_xlabel(f"log10 Ne from {comp} GC-conserving pi"); ax.set_ylabel("log10 GC-changing / GC-conserving ratio")
    ax.set_title(f"({tag}) class mix in the {comp}")

for ax in axes: ax.legend(fontsize=8, loc="best")
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print(f"wrote {OUT}")
