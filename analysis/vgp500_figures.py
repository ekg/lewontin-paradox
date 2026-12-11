#!/usr/bin/env python3
"""VGP-500 v1 figure set — all plots computable from current data.

Outputs PNGs (150 dpi) into results/vgp500/v1/figs/.
"""
from __future__ import annotations

import csv
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy import stats

DATA = Path("/moosefs/erikg/vgp/pri_alt/results")
BUFFALO = Path("/moosefs/erikg/tier3data/composition-20260713/combined_data.tsv")
OUT = Path("/moosefs/erikg/lewontin-paradox/results/vgp500/v1/figs")
OUT.mkdir(parents=True, exist_ok=True)

CLASS_COLORS = {'Fishes': '#2b83ba', 'Mammalia': '#d7191c', 'Aves': '#fdae61', 'Reptilia': '#7b3294', 'Amphibia': '#008837', 'Other': '#999999'}

def normalize_class(c: str) -> str:
    c = (c or "").split()[0]
    if c in ("Mammalia",): return "Mammalia"
    if c in ("Aves",): return "Aves"
    if c in ("Actinopterygii", "Teleostei", "Actinopteri", "Chondrostei", "Holostei",
             "Elasmobranchii", "Holocephali", "Petromyzonti", "Myxini", "Sarcopterygii"):
        return "Fishes"
    if c in ("Reptilia", "Squamata", "Testudines", "Lepidosauria"): return "Reptilia"
    if c in ("Amphibia", "Batrachia", "Lissamphibia"): return "Amphibia"
    return "Other"

def parse_mass(v):
    m = re.match(r"^([\d.]+)(?:-([\d.]+))?", (v or "").strip())
    if not m: return None
    lo = float(m.group(1)); hi = float(m.group(2)) if m.group(2) else lo
    return (lo + hi) / 2

def load(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pi = float(r["pi_snv"])
            mass = parse_mass(r["body_mass_g"]) or parse_mass(r["myhrvold_body_mass_g"])
            rows.append({"species": r["species"], "pi": pi, "mass": mass,
                         "cls": normalize_class(r["class"]), "order": r["order"],
                         "iucn": r["iucn_category"], "nc": r["buffalo_log10Nc"]})
    return rows

primary = load(Path(__file__).resolve().parent.parent / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv")
sens = load(DATA / "analysis_dataset_sensitivity.tsv")
usable = [r for r in primary if r["mass"] and r["pi"] > 0]

def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=150)
    plt.close(fig)
    print(f"saved {name}")

# ---------------- fig 1: the money plot ----------------
fig, ax = plt.subplots(figsize=(8, 6))
for cls in CLASS_COLORS:
    pts = [r for r in usable if r["cls"] == cls]
    if not pts: continue
    ax.scatter([math.log10(r["mass"]) for r in pts], [math.log10(r["pi"]) for r in pts],
               s=14, alpha=0.65, color=CLASS_COLORS[cls], label=f"{cls} ({len(pts)})", edgecolors="none")
x = np.array([math.log10(r["mass"]) for r in usable]); y = np.array([math.log10(r["pi"]) for r in usable])
# two-segment fit
best = None
for x0 in np.quantile(x, np.linspace(0.15, 0.85, 141)):
    dm = np.maximum(x - x0, 0)
    X = np.column_stack([np.ones_like(x), x - x0, dm])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    rss = float(np.sum((y - X @ beta) ** 2))
    if best is None or rss < best["rss"]: best = {"rss": rss, "x0": x0, "beta": beta}
bx = best["x0"]; b = best["beta"]
xs_fit = np.linspace(x.min(), x.max(), 200)
ys_fit = b[0] + b[1] * (xs_fit - bx) + b[2] * np.maximum(xs_fit - bx, 0)
ax.plot(xs_fit, ys_fit, color="black", lw=2, label="two-segment fit")
ax.axvline(bx, color="grey", ls=":", lw=1)
# limit from the limit fit (analysis/limit_fit.R): barely-encompassing cap, one flat line.
# The old 27-point scenario band (3 orders wide, vacuous) is retired; the
# measured-parameter interval (total-pi face [0.0048, 0.0216], central 0.0085,
# from W/S [0.004, 0.018] / median f_ch 0.8347) lives in text/caption only — no band
# is drawn in these figures; the only drawn line is the core limit 0.0165.
LIMIT_TOT = 0.0165   # core-strata limit (limit_fit.R); the old 0.0187 was the whole-genome-strata version
ax.axhline(math.log10(LIMIT_TOT), color="black", ls="--", lw=1.4,
           label=f"core-strata limit {LIMIT_TOT:.4f} (2 above on whole-genome survey π)")
ax.set_xlabel("log10 adult body mass (g)  [inverse census-size proxy]")
ax.set_ylabel("log10 within-individual π (SNV)")
ax.set_title(f"π vs body mass — VGP-500 primary set (n={len(usable)})")
ax.legend(fontsize=8, loc="upper right")
save(fig, "fig01_money_plot.png")

# ---------------- fig 2: direct Nc (Buffalo subset) + Tier-1 catalog ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 5))
sub = [r for r in usable if r["nc"] not in ("NA", "")]
if sub:
    bx2 = np.array([float(r["nc"]) for r in sub]); by2 = np.array([math.log10(r["pi"]) for r in sub])
    for cls in CLASS_COLORS:
        pts = [(a, b2) for a, b2, r in zip(bx2, by2, sub) if r["cls"] == cls]
        if pts: axes[0].scatter(*zip(*pts), s=18, color=CLASS_COLORS[cls], alpha=0.7, label=cls)
    lin = stats.linregress(bx2, by2)
    xs = np.linspace(bx2.min(), bx2.max(), 50)
    axes[0].plot(xs, lin.intercept + lin.slope * xs, "k-", lw=1.5,
                 label=f"slope={lin.slope:.3f} p={lin.pvalue:.2f}")
    axes[0].set_xlabel("log10 census size Nc (Buffalo et al. 2021)")
    axes[0].set_ylabel("log10 π"); axes[0].legend(fontsize=8); axes[0].set_title(f"direct Nc axis (n={len(sub)})")
try:
    bxs, bys, bcl = [], [], []
    with open(BUFFALO) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                pi = float(r["diversity"]); nc = float(r["pred_log10_N"])
            except ValueError: continue
            if pi <= 0 or nc <= 0: continue
            bxs.append(nc); bys.append(math.log10(pi))
            bcl.append(r.get("class", "") or "")
    axes[1].scatter(bxs, bys, s=10, alpha=0.5, color="#88ccee", edgecolors="none")
    axes[1].set_xlabel("log10 census size Nc"); axes[1].set_ylabel("log10 π (literature)")
    axes[1].set_title(f"Buffalo 2021 compiled catalog (n={len(bxs)})\nfor modality comparison")
except FileNotFoundError:
    axes[1].text(0.5, 0.5, "Buffalo table unavailable", ha="center")
save(fig, "fig02_direct_nc_and_tier1.png")

# ---------------- fig 3: the pi spectrum ----------------
fig, ax = plt.subplots(figsize=(8, 5))
sp = sorted(usable, key=lambda r: r["pi"])
ranks = np.arange(len(sp))
ax.bar(ranks, [math.log10(r["pi"]) for r in sp], color=[CLASS_COLORS[r["cls"]] for r in sp], width=1.0)
ax.set_xlabel("species rank (sorted by π)"); ax.set_ylabel("log10 π")
ax.set_title(f"the diversity spectrum: π spans 10^{(math.log10(sp[-1]['pi'])-math.log10(sp[0]['pi'])):.0f}× "
             f"while census sizes span ~10^7× (VGP-500, n={len(sp)})")
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8, label=k)
           for k, c in CLASS_COLORS.items() if any(r["cls"] == k for r in sp)]
ax.legend(handles=handles, fontsize=8, loc="lower right")
save(fig, "fig03_pi_spectrum.png")

# ---------------- fig 4: per-class violins ----------------
fig, ax = plt.subplots(figsize=(8, 5))
order = ["Fishes", "Amphibia", "Reptilia", "Aves", "Mammalia"]
data = [[math.log10(r["pi"]) for r in usable if r["cls"] == c] for c in order]
parts = ax.violinplot(data, showmedians=True)
for pc, c in zip(parts["bodies"], order):
    pc.set_facecolor(CLASS_COLORS[c]); pc.set_alpha(0.6)
parts["cmedians"].set_color("black")
ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels([f"{c} (n={len(d)})" for c, d in zip(order, data)])
ax.set_ylabel("log10 π"); ax.set_title("π distributions by class (primary set)")
save(fig, "fig04_class_violins.png")

# ---------------- fig 5: within-class panels ----------------
fig, axes = plt.subplots(2, 2, figsize=(11, 9), sharex=False, sharey=False)
for axx, cls in zip(axes.flat, ["Aves", "Mammalia", "Fishes", "Reptilia"]):
    pts = [r for r in usable if r["cls"] == cls]
    if not pts: axx.set_visible(False); continue
    xs = np.array([math.log10(r["mass"]) for r in pts]); ys = np.array([math.log10(r["pi"]) for r in pts])
    axx.scatter(xs, ys, s=12, alpha=0.6, color=CLASS_COLORS[cls], edgecolors="none")
    lin = stats.linregress(xs, ys)
    xf = np.linspace(xs.min(), xs.max(), 40)
    axx.plot(xf, lin.intercept + lin.slope * xf, "k-", lw=1.2)
    rho, rp = stats.spearmanr(xs, ys)
    axx.set_title(f"{cls} (n={len(pts)}): ρ={rho:.2f} (p={rp:.1e})", fontsize=10)
    axx.set_xlabel("log10 mass (g)"); axx.set_ylabel("log10 π")
fig.suptitle("within-class π vs mass — coarse phylogenetic control")
save(fig, "fig05_within_class.png")

# ---------------- fig 6: IUCN as ordinal census axis ----------------
fig, ax = plt.subplots(figsize=(8, 5))
cats = ["LC", "NT", "VU", "EN", "CR", "DD", "NE"]
labels = ["LC", "NT", "VU", "EN", "CR", "DD", "NE"]
data = [[math.log10(r["pi"]) for r in usable if r["iucn"] == c] for c in cats]
pos = [i + 1 for i, d in enumerate(data) if d]
data = [d for d in data if d]
bp = ax.boxplot(data, positions=pos, patch_artist=True)
for patch, p in zip(bp["boxes"], pos):
    patch.set_facecolor("#76b7b2"); patch.set_alpha(0.5)
ax.set_xticks(pos); ax.set_xticklabels([labels[p - 1] + f" ({len(d)})" for p, d in zip(pos, data)])
ax.set_ylabel("log10 π")
ax.set_title("π by IUCN category — a mass-independent ordinal census proxy\n"
             "(LC ~ abundant → CR ~ small census; DD/NE uninformative)", fontsize=10)
save(fig, "fig06_iucn_pi.png")

# ---------------- fig 7: Ne compression (scatter, not a connecting line) ----------------
fig, ax = plt.subplots(figsize=(8, 5.5))
mu = 1e-8
ms = np.array([math.log10(r["mass"]) for r in usable])
nes = np.array([r["pi"] / (4 * mu) for r in usable])
for cls in CLASS_COLORS:
    sel = np.array([r["cls"] == cls for r in usable])
    if sel.any():
        ax.scatter(ms[sel], np.log10(nes[sel]), s=14, alpha=0.6,
                   color=CLASS_COLORS[cls], edgecolors="none", label=cls)
ax.axhline(np.log10(nes.min()), ls=":", color="grey", lw=1)
ax.axhline(np.log10(nes.max()), ls=":", color="grey", lw=1)
ne_span = np.log10(nes.max()) - np.log10(nes.min())
mass_span = ms.max() - ms.min()
ax.text(0.02, 0.04,
        f"derived Ne spans {ne_span:.1f} orders\nbody mass spans {mass_span:.1f} orders",
        transform=ax.transAxes, fontsize=9,
        bbox=dict(boxstyle="round", fc="white", ec="grey", alpha=0.85))
ax.set_xlabel("log10 adult body mass (g)")
ax.set_ylabel("log10 derived Ne = log10[\u03c0/(4\u03bc)]  (\u03bc = 1e-8)")
ax.set_title(f"the compression on the mass axis (n={len(usable)} species; each point is a species)", fontsize=10)
ax.legend(fontsize=8, title="class", title_fontsize=8)
save(fig, "fig07_ne_compression.png")

# ---------------- fig 8: direction consistency QC ----------------
fig, ax = plt.subplots(figsize=(6.5, 6))
pairs = []
with open(DATA / "pi_per_pair_qc.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            fwd, rev = r["direction_coverage"] and None, None
        except Exception:
            pass
        pairs.append(r)
# load per-direction values from complete.json
import json
fx, fy, flag = [], [], []
for d in sorted(Path("/moosefs/erikg/vgp/pri_alt/results/pairs").iterdir()):
    c = d / ".complete.json"
    if not c.exists(): continue
    p = json.load(open(c))
    pd_ = p["per_direction"]
    if len(pd_) < 2: continue
    vals = [v["pi_snv"] for v in pd_.values() if v["pi_snv"] is not None]
    if len(vals) == 2:
        fx.append(math.log10(vals[0])); fy.append(math.log10(vals[1]))
        flag.append("DIRECTION_DISCREPANCY>20%" in json.dumps(p["directions"]) and "" or "")
ax.scatter(fx, fy, s=8, alpha=0.5, color="#4477aa", edgecolors="none")
lim = [min(min(fx), min(fy)) - 0.2, max(max(fx), max(fy)) + 0.2]
ax.plot(lim, lim, "k-", lw=1)
ax.set_xlabel("log10 π (direction A as query)"); ax.set_ylabel("log10 π (direction B as query)")
import numpy as np
axx, ayy = 10 ** np.array(fx), 10 ** np.array(fy)
med = float(np.median(100 * np.abs(axx - ayy) / ((axx + ayy) / 2)))
ax.set_title(f"direction consistency, n={len(fx)} pairs (median |Δ| {med:.1f}%)", fontsize=10)
save(fig, "fig08_direction_consistency.png")

# ---------------- fig 9: base-level 1:1 coverage vs pi (corrected metric) ----------------
fig, ax = plt.subplots(figsize=(7, 5))
import csv as _csv
xs, ys, cols = [], [], []
with open(DATA / "base_coverage_per_pair.tsv") as fh:
    for r in _csv.DictReader(fh, delimiter="\t"):
        if r["mean_target_frac"] in ("NA", "") or r["pi_snv_mean"] in ("NA", ""):
            continue
        xs.append(float(r["mean_target_frac"])); ys.append(math.log10(float(r["pi_snv_mean"])))
ax.scatter(xs, ys, s=8, alpha=0.5, color="#ccbb44", edgecolors="none")
ax.set_xlabel("fraction of target assembly bases in the exact-1:1 alignment set")
ax.set_ylabel("log10 π")
ax.set_title("base-level 1:1 coverage vs π (replaces record-count fraction)", fontsize=10)
save(fig, "fig09_collapse_rate.png")

# ---------------- fig 10: order-level bubble medians ----------------
fig, ax = plt.subplots(figsize=(8, 6))
by_order = {}
for r in usable:
    by_order.setdefault((r["order"], r["cls"]), []).append(r)
items = [((o, c), rs) for (o, c), rs in by_order.items() if len(rs) >= 4]
for (o, c), rs in items:
    ax.scatter(math.log10(np.median([r["mass"] for r in rs])),
               math.log10(np.median([r["pi"] for r in rs])),
               s=len(rs) * 12, color=CLASS_COLORS[c], alpha=0.55, edgecolors="none")
    ax.annotate(o[:16], (math.log10(np.median([r["mass"] for r in rs])),
                math.log10(np.median([r["pi"] for r in rs]))), fontsize=5, alpha=0.8)
ax.set_xlabel("median log10 mass (g)"); ax.set_ylabel("median log10 π")
ax.set_title(f"order-level view (orders with n≥4; n={len(items)} orders, {sum(len(v) for _, v in items)} species)")
save(fig, "fig10_order_bubbles.png")

# ---------------- fig 11: the floor pile-up ----------------
fig, ax = plt.subplots(figsize=(8, 5))
small = [r["pi"] for r in usable if math.log10(r["mass"]) < 2.0]
ax.hist([math.log10(p) for p in small], bins=36, color="#76b7b2", alpha=0.7)
for v, lab, ls in [(LIMIT_TOT, "measured core limit 0.0165", "--")]:
    ax.axvline(math.log10(v), ls=ls, color="black", lw=1)
    ax.text(math.log10(v), ax.get_ylim()[1] * 0.95, f" {lab}", fontsize=7, rotation=90, va="top")
ax.set_xlabel("log10 π (species under 100 g — the high-Nc side)")
ax.set_ylabel("n species")
ax.set_title(f"does the pile sit at the floor? (n={len(small)} small-bodied species)", fontsize=10)
save(fig, "fig11_floor_pileup.png")

# ---------------- fig 12: sensitivity overlay ----------------
fig, ax = plt.subplots(figsize=(8, 6))
ax.scatter([math.log10(r["mass"]) for r in usable if r["mass"]],
           [math.log10(r["pi"]) for r in usable], s=12, alpha=0.45, color="#bbbbbb",
           label=f"primary (n={len(usable)})", edgecolors="none")
ss = [r for r in sens if r["mass"]]
ax.scatter([math.log10(r["mass"]) for r in ss], [math.log10(r["pi"]) for r in ss],
           s=26, color="#cc3311", marker="D", label=f"triage sensitivity (n={len(ss)})", edgecolors="black", linewidths=0.3)
ax.axhline(math.log10(LIMIT_TOT), color="black", ls="--", lw=1.2)
ax.set_xlabel("log10 mass (g)"); ax.set_ylabel("log10 π")
ax.set_title("sensitivity set (segdup-screen candidates, direction flags) vs primary cloud")
ax.legend(fontsize=9)
save(fig, "fig12_sensitivity_overlay.png")

print(f"\n{len(list(OUT.glob('*.png')))} figures in {OUT}")
