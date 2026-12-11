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
        pi_ch_core = pi_core - pi_co_core
        pi_co_fringe = pi_fringe / (1 + ratio_fringe)
        pi_ch_fringe = pi_fringe - pi_co_fringe
        rows.append(dict(k=k, nc=nc[k], clade=clade_of(k),
                         f_fringe=f_fringe,
                         pi_co_core=pi_co_core, pi_ch_core=pi_ch_core,
                         pi_co_fringe=pi_co_fringe, pi_ch_fringe=pi_ch_fringe,
                         log_ratio_core=math.log10(ratio_core) if ratio_core > 0 else None,
                         log_ratio_fringe=math.log10(ratio_fringe) if ratio_fringe > 0 else None))

COLORS = {"fish": "#2b83ba", "mammalia": "#d7191c", "aves": "#fdae61",
          "reptilia": "#7b3294", "amphibia": "#008837", "other": "#999999"}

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

# (B) direct stratum scatter: pi_GC-changing vs pi_GC-conserving, core vs fringe
ax = axes[1]
for comp, mk in (("core", "o"), ("fringe", "^")):
    for g in ["fish", "mammalia", "aves"]:
        pts = [(r[f"pi_co_{comp}"], r[f"pi_ch_{comp}"]) for r in rows
               if r["clade"] == g and r[f"pi_co_{comp}"] and r[f"pi_ch_{comp}"]]
        if len(pts) < 5: continue
        xs, ys = zip(*[(math.log10(a), math.log10(b)) for a, b in pts])
        ax.scatter(xs, ys, s=14, alpha=0.6, marker=mk, color=COLORS[g],
                   label=f"{g} {comp} ({len(pts)})", edgecolors="none")
lims = [min(x for r in rows if r["pi_co_core"] for x in [math.log10(r["pi_co_core"])]),
        max(x for r in rows if r["pi_co_fringe"] for x in [math.log10(r["pi_co_fringe"])])]
ax.plot(lims, lims, color="black", ls=":", lw=1.2, label="identity")
ax.set_xlabel("log₁₀ π GC-conserving (compartment)")
ax.set_ylabel("log₁₀ π GC-changing (compartment)")
ax.set_title("(B) strata track each other in both compartments\n(no saturation; derived Nₑ axes retired)")

# (C) class ratio on the census axis — PGLS slopes annotated from the
# committed sign-structure table (results/.../sign_structure.tsv; official
# VGP tree, independent contrasts; birds n.s. under PGLS — the raw OLS
# 'birds fall' was a phylogenetic artifact and is NOT drawn).
ax = axes[2]
PGLS = {"fish": (-0.0069, 0.039), "mammalia": (+0.0141, 0.035), "aves": (+0.017, 0.31)}
for g in ["fish", "mammalia", "aves"]:
    pts = [(r["nc"], r["log_ratio_core"]) for r in rows
           if r["clade"] == g and r["log_ratio_core"] is not None]
    if len(pts) < 5: continue
    xs, ys = zip(*[(math.log10(n), y) for n, y in pts])
    ax.scatter(xs, ys, s=14, alpha=0.6, color=COLORS[g], label=f"{g} ({len(pts)})", edgecolors="none")
for g, (sl, pv) in PGLS.items():
    star = "⁺" if pv < 0.05 else "ⁿ·ˢ·"
    ax.annotate(f"{g} PGLS {sl:+.4f}/dec{star} (p={pv:.2f})",
                xy=(0.03, 0.22 - 0.10 * ["fish", "mammalia", "aves"].index(g)),
                xycoords="axes fraction", fontsize=8, color=COLORS[g])
ax.set_xlabel("log₁₀ actual census size N_c")
ax.set_ylabel("log₁₀ GC-changing / GC-conserving ratio (core)")
ax.set_title("(C) class mix vs census — PGLS per clade\n(fish −, mammals +; birds n.s.)")

for ax in axes: ax.legend(fontsize=8, loc="best")
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print(f"wrote {OUT}")
