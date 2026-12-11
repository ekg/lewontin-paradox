#!/usr/bin/env python3
"""Where does the measured-parameter central value sit in the observed distribution?

The measured-parameter W/S central value is mu_SW/(u*delta) = 0.0071 at mu =
1e-8, with the measured ranges spanning [0.004, 0.018]. EPISTEMICS: it is a
PERCENTILE statement, not a bound -- exceedance is the upper tail crossing
the central value, and its rise with census says the tail crosses at high
census, NOT that species approach a bound from below. The cap-vs-central
factor (0.0127 / 0.0071 = 1.78) is the height budget's own tension re-shown,
not resolved. This script reports, without any fitting:

  (1) the weighted percentile at which the measured central value falls in
      the observed distribution of the W/S stratum pi_ch;
  (2) the fraction of species exceeding the measured central value and the
      exact fitted envelope, by census tier;
  (3) the same by census decade (tail-crossing profile, not approach).

Two weightings are reported: uniform, and w = log10(Nc), a mild emphasis on
equilibrated high-census populations (effective sample size 257/275, so it is
not a concentration). The two agree, which is the point: the statement does
not depend on a weighting choice.

Outputs:
  results/vgp500/v1/swdef_audit/ceiling_percentile.tsv
  results/vgp500/v1/figs/fig_ceiling_percentile.png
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
OUT = ROOT / "results/vgp500/v1/figs/fig_ceiling_percentile.png"
TSV = ROOT / "results/vgp500/v1/swdef_audit/ceiling_percentile.tsv"
CEIL_CENTRAL = 0.0071      # measured-parameter central VALUE (not a bound)
CEIL_LO, CEIL_HI = 0.004, 0.018
ENVELOPE = 0.012154652     # EXACT fitted one-sided envelope (Nc>=1e7,
                           # screened); at the cap 0.01265858 zero species
                           # are above by construction; with the exact
                           # envelope only Spea is above (1/275) -- the
                           # rounded 0.0121 wrongly counted Peromyscus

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

def pct_of(v, weights, target):
    """weighted percentile of `target` within the distribution v"""
    w = weights / weights.sum()
    o = np.argsort(v)
    return float(np.interp(target, v[o], np.cumsum(w[o])))

rows = []
for name, w in [("uniform", np.ones_like(y)), ("log10_nc", w_log)]:
    ess = 1.0 / np.sum((w / w.sum()) ** 2)
    for label, val in [("central", CEIL_CENTRAL), ("range_lo", CEIL_LO),
                       ("range_hi", CEIL_HI), ("envelope", ENVELOPE)]:
        rows.append({"weighting": name, "ess_species": ess, "quantity": label,
                     "value": val, "weighted_percentile": 100 * pct_of(y, w, val),
                     "frac_above": float(np.sum((w / w.sum())[y > val]))})
    for lo in [0, 1e5, 1e6, 1e7, 1e8]:
        m = nc >= lo
        rows.append({"weighting": name, "ess_species": ess,
                     "quantity": f"tier_nc_ge_{lo:.0e}", "value": np.nan,
                     "n": int(m.sum()),
                     "frac_above": float(np.mean(y[m] > CEIL_CENTRAL)),
                     "frac_above_envelope": float(np.mean(y[m] > ENVELOPE))})
    for d, g in r.assign(dec=np.floor(np.log10(nc))).groupby("dec"):
        if len(g) >= 5:
            rows.append({"weighting": name, "ess_species": ess,
                         "quantity": f"decade_1e{int(d)}", "value": np.nan,
                         "n": len(g),
                         "frac_above": float(np.mean(g.pi_ch > CEIL_CENTRAL)),
                         "frac_above_envelope": float(np.mean(g.pi_ch > ENVELOPE))})
res = pd.DataFrame(rows)
res.to_csv(TSV, sep="\t", index=False)

p_uni = pct_of(y, np.ones_like(y), CEIL_CENTRAL) * 100
p_log = pct_of(y, w_log, CEIL_CENTRAL) * 100
above = y > CEIL_CENTRAL
print(f"n = {len(y)}; median pi_ch = {np.median(y):.5f}; max = {y.max():.5f}")
print(f"measured central value {CEIL_CENTRAL} sits at weighted percentile: "
      f"uniform {p_uni:.1f}%, log10Nc {p_log:.1f}%")
print(f"species above it: {above.sum()} = {100*above.mean():.1f}% "
      f"(median Nc above {np.median(nc[above]):.3g}, below {np.median(nc[~above]):.3g})")
for lo in [1e5, 1e6, 1e7, 1e8]:
    m = nc >= lo
    print(f"  Nc>={lo:.0e}: n={m.sum():3d}  above central {100*np.mean(y[m]>CEIL_CENTRAL):5.1f}%"
          f"  above envelope {100*np.mean(y[m]>ENVELOPE):4.1f}%")

# ------------------------------ figure ------------------------------
fig = plt.figure(figsize=(14.2, 5.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.5, 1.05, 1.05], wspace=0.26)
ax, ax2, ax3 = (fig.add_subplot(gs[0, i]) for i in range(3))

CL = {"Aves": "#ee6677", "Mammalia": "#cc3311", "Actinopterygii": "#4477aa",
      "Teleostei": "#4477aa", "Elasmobranchii": "#228833", "Reptilia": "#aa3377",
      "Squamata": "#aa3377", "Testudines": "#aa3377", "Amphibia": "#99ddff",
      "Chondrostei": "#228833", "Holostei": "#228833", "Myxini": "#bbbbbb",
      "Petromyzonti": "#bbbbbb"}
ax.axhspan(CEIL_LO, CEIL_HI, color="#76b7b2", alpha=0.14,
           label="measured-parameter range [0.004, 0.018]")
ax.scatter(nc[~above], y[~above], s=13, alpha=0.5, color="#9fc3da",
           edgecolors="none", label=f"below central ({int((~above).sum())})")
ax.scatter(nc[above], y[above], s=26, alpha=0.9, color="#cc3311",
           edgecolors="white", linewidths=0.4,
           label=f"above central ({int(above.sum())})")
ax.axhline(CEIL_CENTRAL, color="#0b6e62", ls="--", lw=1.9,
           label=f"measured central value {CEIL_CENTRAL}")
ax.axhline(ENVELOPE, color="#333333", ls=":", lw=1.4,
           label=f"fitted one-sided envelope {ENVELOPE:.4f}")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("actual census size $N_c$")
ax.set_ylabel("core $\\pi_{GC-ch}$ (W/S stratum)")
ax.set_title("A.  The central value is a percentile, not a bound")
ax.legend(fontsize=6.9, loc="lower right", framealpha=0.93)

o = np.argsort(y)
cwu = np.cumsum((np.ones_like(y) / len(y))[o])
cwl = np.cumsum((w_log / w_log.sum())[o])
ax2.plot(y[o], 100 * cwu, color="#4477aa", lw=2.0, label="uniform")
ax2.plot(y[o], 100 * cwl, color="#cc3311", lw=2.0, ls="--", label="weighted by $\\log_{10}N_c$")
for val, lab, col in [(CEIL_CENTRAL, f"{CEIL_CENTRAL}", "#0b6e62"),
                      (ENVELOPE, f"{ENVELOPE}", "#333333")]:
    ax2.axvline(val, color=col, ls=":", lw=1.4)
    ax2.annotate(f"{lab}  (p{pct_of(y, w_log, val)*100:.0f})",
                 xy=(val, pct_of(y, w_log, val) * 100),
                 xytext=(-6, -30), textcoords="offset points",
                 fontsize=7.4, color=col, ha="right")
ax2.set_xscale("log")
ax2.set_xlabel("core $\\pi_{GC-ch}$ (W/S stratum)")
ax2.set_ylabel("cumulative percent of species")
ax2.set_title("B.  The central value sits at the ~90th percentile")
ax2.legend(fontsize=7.4, loc="upper left", framealpha=0.93)
ax2.set_ylim(0, 101)

tiers = [1e4, 1e5, 1e6, 1e7, 1e8]
fr, ns = [], []
for lo in tiers:
    m = nc >= lo
    fr.append(100 * np.mean(y[m] > CEIL_CENTRAL)); ns.append(int(m.sum()))
xs = np.arange(len(tiers))
ax3.plot(xs, fr, "o-", color="#cc3311", lw=2.0, ms=7)
for x, f, nn in zip(xs, fr, ns):
    ax3.annotate(f"{f:.1f}%\n{nn}", xy=(x, f), xytext=(0, 8),
                 textcoords="offset points", fontsize=7.2, ha="center")
ax3.set_xticks(xs)
ax3.set_xticklabels([f"$\\geq10^{{{int(np.log10(t))}}}$" for t in tiers], fontsize=8)
ax3.set_xlabel("census tier ($N_c$ at or above)")
ax3.set_ylabel("% above the central value")
ax3.set_title("C.  The upper tail crosses the central value at high census")
ax3.set_ylim(0, max(fr) * 1.45)

fig.suptitle("The measured central value falls at the ~90th percentile of "
             "observed W/S diversity; its exceedances (the upper tail "
             "crossing it) concentrate at high census", fontsize=12.5)
fig.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"\nwrote {OUT}\nwrote {TSV}")
