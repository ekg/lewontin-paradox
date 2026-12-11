#!/usr/bin/env python3
"""The central fit: the neutral+gBGC ceiling fitted to the upper quantile of the data.

The theory gives one parameter. With N_e := N_c it is

    pi_ch(N_c; u*delta) = 4 N_c mu / (1 + 4 N_c u*delta),      mu = 1e-8,

a curve that rises and then flattens at the W/S ceiling mu/(u*delta). A ceiling
is an upper envelope, so the curve is fitted as a weighted upper quantile of the
observed pi_ch -- weighted pinball loss at level tau, with weights
w = log10(N_c) to give the more equilibrated large-census populations a mild
extra say (effective sample size 257 of 275, so no concentration). tau = 0.5
reproduces the "through the middle of the cloud" fit that understates a bound;
tau -> 1 approaches the one-sided envelope.

Result at tau = 0.99: u*delta = 8.2e-7, W/S ceiling 0.0122 (total-pi
descriptive central equivalent only at the median diversity share 0.8347 (not a bound; no constant-share column in the TSV)). For comparison the measured-parameter
central is u*delta = 1.40e-6 -> ceiling 0.0071, spanning [0.004, 0.018] over
the full measured ranges. The fitted ceiling is therefore ~1.7x ABOVE the
measured central ceiling (equivalently the fitted u*delta is ~1.7x BELOW the
measured central u*delta), and inside the measured range.

The exceedance structure is the honest caveat and is reported in panel C: the
measured central value 0.0071 is not itself a bound, 23 of 275 species sit
above it, and the excess is concentrated at high census -- so the central
parameter value is set low for large populations rather than being approached
from below.

Outputs:
  results/vgp500/v1/swdef_audit/ceiling_quantile_fit.tsv
  results/vgp500/v1/figs/fig_ceiling_quantile_fit.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DS = ROOT / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
RATES = ROOT / "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
OUT = ROOT / "results/vgp500/v1/figs/fig_ceiling_quantile_fit.png"
TSV = ROOT / "results/vgp500/v1/swdef_audit/ceiling_quantile_fit.tsv"
MU = 1e-8
F_CH = 0.8347   # median diversity share pi_ch/pi_total
CEIL_CENTRAL = 0.0071
CEIL_LO, CEIL_HI = 0.004, 0.018
TAU = 0.99

def key_of(s):
    w = "".join(c for c in s.lower().replace("(", " ").replace(")", "")
                if c.isalnum() or c == " ").split()
    return "_".join(w[:2])

ds = pd.read_csv(DS, sep="\t", dtype=str)
ds = ds[ds.species != "?"]
ds["k2"] = ds.species.map(key_of)
ds["nc"] = pd.to_numeric(ds.nc_value, errors="coerce")
lu = ds.dropna(subset=["nc"]).drop_duplicates("k2").set_index("k2")
r = pd.read_csv(RATES, sep="\t")
r["k2"] = r.species.map(key_of)
r = r[r.k2.isin(lu.index)].copy()
r["nc"] = lu.loc[r.k2, "nc"].values
r["species_full"] = lu.loc[r.k2, "species"].values
r["class"] = lu.loc[r.k2, "class"].values
pi_core = pd.to_numeric(r.pi_core, errors="coerce")
ratio_core = pd.to_numeric(r.ratio_core, errors="coerce")
r["pi_ch"] = pi_core - pi_core / (1 + ratio_core)
r = r[np.isfinite(r.nc) & np.isfinite(r.pi_ch) & (r.nc > 0) & (r.pi_ch > 0)]
r = r.sort_values("nc").reset_index(drop=True)
nc, y = r.nc.values, r.pi_ch.values
w_log = np.log10(nc)

UD = np.logspace(-12, -2, 8000)
def curve(u, ud):
    return 4 * u * MU / (1 + 4 * u * ud)

rows = []
for tau in [0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99]:
    w = w_log / w_log.sum()
    f = curve(nc[:, None], UD[None, :])
    res = y[:, None] - f
    loss = np.sum(w[:, None] * np.maximum(tau * res, (tau - 1) * res), axis=0)
    ud = UD[np.argmin(loss)]
    # W/S FACE ONLY: no constant-share total equivalent for a fitted
    # envelope (shares vary; a median share is not a bound)
    rows.append({"tau": tau, "u_delta": ud, "ceiling_ws": MU / ud,
                 "frac_above": float(np.sum(w[y > curve(nc, ud)])),
                 "ess_species": 1.0 / np.sum(w ** 2), "n": len(nc)})
res = pd.DataFrame(rows)
res.to_csv(TSV, sep="\t", index=False)
hit = res[np.isclose(res.tau, TAU)].iloc[0]
print(res.round(5).to_string(index=False))
print(f"\nfitted W/S ceiling at tau={TAU}: {hit.ceiling_ws:.4f} "
      f"(u*d={hit.u_delta:.3g}); central {CEIL_CENTRAL} -> ratio "
      f"{hit.ceiling_ws/CEIL_CENTRAL:.2f}x (W/S face only)")

# ------------------------------ figure ------------------------------
fig = plt.figure(figsize=(14.4, 5.7))
gs = fig.add_gridspec(1, 3, width_ratios=[1.6, 1.0, 0.95], wspace=0.27)
ax, ax2, ax3 = (fig.add_subplot(gs[0, i]) for i in range(3))

CL = {"Aves": "#ee6677", "Mammalia": "#cc3311", "Actinopterygii": "#4477aa",
      "Teleostei": "#4477aa", "Elasmobranchii": "#228833", "Reptilia": "#aa3377",
      "Squamata": "#aa3377", "Testudines": "#aa3377", "Amphibia": "#99ddff",
      "Chondrostei": "#228833", "Holostei": "#228833", "Myxini": "#bbbbbb",
      "Petromyzonti": "#bbbbbb"}
ax.axhspan(CEIL_LO, CEIL_HI, color="#76b7b2", alpha=0.13,
           label="measured range [0.004, 0.018]")
for cl in sorted(r["class"].dropna().unique()):
    s = r[r["class"] == cl]
    ax.scatter(s.nc, s.pi_ch, s=12, alpha=0.55, color=CL.get(cl, "#888888"),
               edgecolors="none", label=cl)
u_line = np.logspace(np.log10(nc.min()), np.log10(nc.max()), 500)
ax.plot(u_line, curve(u_line, hit.u_delta), color="black", lw=2.6,
        label=f"fit to the upper quantile (τ={TAU}, γ=log$N_c$): "
              f"uδ={hit.u_delta:.2g}, ceiling {hit.ceiling_ws:.4f}")
ax.axhline(hit.ceiling_ws, color="black", ls=":", lw=1.0)
ax.axhline(CEIL_CENTRAL, color="#0b6e62", ls="--", lw=1.8,
           label=f"measured central value {CEIL_CENTRAL}")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("actual census size $N_c$")
ax.set_ylabel("core $\\pi_{GC-ch}$ (W/S stratum)")
ax.set_title("A.  The ceiling fitted to the upper quantile")
ax.legend(fontsize=6.4, loc="lower right", framealpha=0.93)

ax2.plot(res.tau, res.ceiling_ws, "o-", color="#333333", lw=2.0, ms=6,
         label="fitted W/S ceiling")
ax2.axhline(CEIL_CENTRAL, color="#0b6e62", ls="--", lw=1.5,
            label=f"measured central {CEIL_CENTRAL}")
ax2.axhline(CEIL_HI, color="#76b7b2", ls=":", lw=1.3,
            label=f"measured range top {CEIL_HI}")
ax2.axvline(TAU, color="#cc3311", ls=":", lw=1.2)
ax2.set_xlabel("quantile level τ (1 = one-sided envelope)")
ax2.set_ylabel("implied W/S ceiling $\\mu/(u\\delta)$")
ax2.set_title("B.  Ceiling estimate vs quantile level")
ax2.legend(fontsize=6.8, loc="upper left", framealpha=0.93)

o = np.argsort(y)
cw = np.cumsum((w_log / w_log.sum())[o])
ax3.plot(y[o], 100 * cw, color="#4477aa", lw=2.0)
ax3.axvline(CEIL_CENTRAL, color="#0b6e62", ls="--", lw=1.4)
ax3.axvline(hit.ceiling_ws, color="#333333", ls=":", lw=1.4)
pct_c = 100 * np.interp(CEIL_CENTRAL, y[o], cw)
ax3.annotate(f"{CEIL_CENTRAL}\np{pct_c:.0f}", xy=(CEIL_CENTRAL, pct_c),
             xytext=(-8, -34), textcoords="offset points", fontsize=7.4,
             color="#0b6e62", ha="right")
ax3.annotate(f"{hit.ceiling_ws:.4f}\nthe fitted ceiling",
             xy=(hit.ceiling_ws, 100 * np.interp(hit.ceiling_ws, y[o], cw)),
             xytext=(-8, -46), textcoords="offset points", fontsize=7.4,
             color="#333333", ha="right")
ax3.set_xscale("log"); ax3.set_ylim(0, 101)
ax3.set_xlabel("core $\\pi_{GC-ch}$")
ax3.set_ylabel("cumulative percent of species")
ax3.set_title("C.  Where the two values sit")

fig.suptitle(f"Fitting the neutral+gBGC ceiling to the upper quantile of π$_{{GC-ch}}$: "
             f"W/S ceiling {hit.ceiling_ws:.4f} (uδ = {hit.u_delta:.2g} at μ = $10^{{-8}}$)",
             fontsize=12.5)
fig.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"\nwrote {OUT}\nwrote {TSV}")
