#!/usr/bin/env python3
"""Sensitivity: power-law Ne(Nc) scaling cannot rescue the global bound.

We generalize the census-axis neutral-plus-gBGC expectation by substituting
N_e = a N_c^b into H(N_e) = 4 N_e mu / (1 + 4 N_e u delta):

    pi_ch(N_c) = A (N_c/K)^b / (1 + (N_c/K)^b),
    A = mu/(u delta),  K^b = 1/(4 u delta a),  mu = 1e-8.

The one-sided fit requires every point on/below the curve and minimizes
the log-slack. A is profiled out as the exact minimum that covers the
set. b free gives b ~ 2.28 and absurd N_e >> N_c at high census (not
Lewontin compression); fixing b = 1 gives N_e ~ 2,479 N_c; fixing
b = 0.087 (the derived-Ne census regression slope) drives K to a
boundary -- a flat envelope with no identified scale, not a scaling law.

Outputs: swdef_audit/central_gbgc_scaling_fit.tsv
        figs/fig_central_gbgc_scaling_fit.png
"""
from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DS = ROOT / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
RATES = ROOT / "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
OUT = ROOT / "results/vgp500/v1/figs/fig_central_gbgc_scaling_fit.png"
TSV = ROOT / "results/vgp500/v1/swdef_audit/central_gbgc_scaling_fit.tsv"
MU = 1e-8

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
r["pi_ch"] = r.pi_core - r.pi_core / (1 + r.ratio_core)
r = r[np.isfinite(r.nc) & np.isfinite(r.pi_ch) & (r.nc > 0) & (r.pi_ch > 0)]
x = np.log10(r.nc.values)
y = r.pi_ch.values
nc = r.nc.values

def shape(logK, b):
    z = b * (x - logK)
    return 1 / (1 + np.exp(-np.clip(z, -700, 700)))

def profile(par):
    logK, b = par
    g = shape(logK, b)
    A = np.max(y / g)
    f = A * g
    return A, f

def fit(b_fixed=None):
    if b_fixed is None:
        fun = lambda p: np.mean(np.log(profile(p)[1] / y))
        res = differential_evolution(fun, [(-2, 16), (0.01, 3.0)],
                                     seed=4, tol=1e-10, polish=True)
        logK, b = res.x
    else:
        b = b_fixed
        fun = lambda z: np.mean(np.log(profile([z[0], b])[1] / y))
        res = differential_evolution(fun, [(-2, 16)], seed=4,
                                     tol=1e-10, polish=True)
        logK = res.x[0]
    A, f = profile((logK, b))
    K = 10 ** logK
    ud = MU / A
    a = A / (4 * MU * K ** b)
    return dict(b=b, K=K, A=A, u_delta=ud, a=a,
                mean_log_slack=float(np.mean(np.log(f / y))),
                max_y_over_f=float(np.max(y / f)),
                Ne_1e6=a * 1e6 ** b, Ne_1e12=a * 1e12 ** b,
                NeNc_1e6=a * 1e6 ** (b - 1),
                NeNc_1e12=a * 1e12 ** (b - 1))

rows = []
for label, b in [("free", None), ("fixed_1", 1.0), ("fixed_0.5", 0.5),
                 ("measured_slope", 0.087)]:
    o = fit(b)
    o["model"] = label
    o["K_at_boundary"] = bool(o["K"] < 0.011)
    rows.append(o)
    print(label, o)
res = pd.DataFrame(rows)
res = res[["model", "b", "K", "A", "u_delta", "a", "mean_log_slack",
           "Ne_1e6", "Ne_1e12", "NeNc_1e6", "NeNc_1e12", "max_y_over_f", "K_at_boundary"]]
res.to_csv(TSV, sep="\t", index=False)

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.7))
ax.scatter(nc, y, s=13, alpha=0.55, color="#4477aa", edgecolors="none")
nc_line = np.logspace(np.log10(nc.min()), np.log10(nc.max()), 600)
styles = {"free": ("black", "-"), "fixed_1": ("#cc3311", "--"),
          "measured_slope": ("#228833", ":")}
for o in rows:
    if o["model"] not in styles:
        continue
    c, ls = styles[o["model"]]
    g = 1 / (1 + np.exp(-np.clip(o["b"] * (np.log10(nc_line) - np.log10(o["K"])), -700, 700)))
    label = (f"b={o['b']:.2f}" if o["model"] == "free"
             else ("b=1 (N_e∝N_c)" if o["model"] == "fixed_1"
                   else "b=0.087 (measured Ne–Nc slope)"))
    ax.plot(nc_line, o["A"] * g, color=c, ls=ls, lw=2.0, label=label)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("actual census size $N_c$")
ax.set_ylabel("core $pi_{GC-ch}$ (W/S stratum)")
ax.set_title("A. One-sided envelopes with $N_e=aN_c^b$")
ax.legend(fontsize=8, loc="lower right")

nc_grid = np.logspace(np.log10(nc.min()), np.log10(nc.max()), 400)
for o in rows:
    if o["model"] not in styles:
        continue
    c, ls = styles[o["model"]]
    ne = o["a"] * nc_grid ** o["b"]
    ax2.plot(nc_grid, ne, color=c, ls=ls, lw=2.0,
             label=f"{o['model']}: $N_e$ at $10^6$ = {o['Ne_1e6']:.1e}")
ax2.plot(nc_grid, nc_grid, color="#999999", lw=1.0, ls="-.", label="$N_e=N_c$")
ax2.set_xscale("log"); ax2.set_yscale("log")
ax2.set_xlabel("actual census size $N_c$")
ax2.set_ylabel("implied effective size $N_e=aN_c^b$")
ax2.set_title("B. The scaling required by each one-sided envelope")
ax2.legend(fontsize=7.5, loc="upper left")
fig.suptitle("Power-law $N_e\\sim N_c$ scaling does not rescue the census-axis ceiling", fontsize=12)
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print(f"wrote {OUT}\nwrote {TSV}")
