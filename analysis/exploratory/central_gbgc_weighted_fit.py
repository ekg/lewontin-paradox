#!/usr/bin/env python3
"""Central figure: census-weighted upper-quantile fit of the W/S ceiling.

Why weight by census. A species' within-individual heterozygosity reflects its
long-term coalescent N_e, not its current census. At small census, pi is
dominated by drift and recent history -- bottlenecks, founding, admixture -- so
those species are noisy about where the ceiling sits (and a minority have
pi_ch > 4 N_c mu, which no positive u*delta can accommodate under N_e := N_c).
Large-census populations are closer to equilibrium and therefore carry the
information about the ceiling. We encode that with weights

    w_i = (N_c,i / median N_c)^gamma,

and fit the W/S-stratum neutral+gBGC expectation by weighted quantile
(pinball) regression at level tau:

    f(N_c; u*delta) = 4 N_c mu / (1 + 4 N_c u*delta),     mu = 1e-8.

tau = 1 recovers the one-sided envelope; tau < 1 allows a weighted fraction
1 - tau of species above the curve, which is the honest statement when the
population is a mixture of equilibrated species and species dominated by
history. The fit is one-parameter, so it is solved on an exact grid.

Weighting by the predictor is a MODELLING CHOICE, not a measurement: it
encodes how much a point's position reflects equilibrium rather than history.
We therefore report the whole (gamma, tau) surface, the effective sample size
1/sum(w^2), a leave-one-out (jackknife) over the highest-census species, and a
bootstrap of the high-census tail -- so the dependence is visible rather than
assumed.

STATUS: EXPLORATORY, NOT IN THE PAPER. Holding this out was agreed by both
review lanes because the estimator degenerates: with w ~ N_c^gamma over an
11-decade census range the effective sample size 1/sum(w^2) collapses to
51 (gamma=0.25), 4.2 (0.5), 2.3 (0.75) and 1.8 (1.0) species, and Electrona
antarctica alone carries 41-73% of the weight from gamma=0.5 upward. The
apparent "convergence" of the ceiling to 0.0112 is therefore a
one/two-species fit, not an equilibrated-population estimate, and is not
independent support for the ceiling. The equilibrated-end idea is already
in the paper, transparently and without weights, as the N_c >= 1e7
one-sided envelope (central_gbgc_fit.py: u*delta = 8.23e-7, binding
Peromyscus, n=82).

tau = 1.0 is EXCLUDED: the weighted pinball loss is flat at zero for any
curve covering every point, so the grid returns u*delta -> 1e-12 and a
spurious ceiling of 1e4. Those rows were a grid artifact.

Outputs (kept local to this directory so they cannot be cited as results):
  analysis/exploratory/central_gbgc_weighted_fit.tsv
  analysis/exploratory/fig_central_gbgc_weighted_fit.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent.parent
DS = ROOT / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
RATES = ROOT / "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
FLAGS = ROOT / "results/vgp500/v1/swdef_audit/species_survey_protocol.tsv"
OUT = Path(__file__).resolve().parent / "fig_central_gbgc_weighted_fit.png"
TSV = Path(__file__).resolve().parent / "central_gbgc_weighted_fit.tsv"
MU = 1e-8
F_CH = 0.76
MEAS_CENTRAL_WS = 0.0071
CAP_IMPLIED_WS = 0.0127
HARD_N7_WS = 0.01215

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
fl = pd.read_csv(FLAGS, sep="\t")
fl["k2"] = fl.species.map(key_of)
fm = fl.drop_duplicates("k2").set_index("k2").flag.to_dict()
r["flag"] = r.k2.map(fm).fillna(0)
r = r[np.isfinite(r.nc) & np.isfinite(r.pi_ch) & (r.nc > 0) & (r.pi_ch > 0)]
r = r.sort_values("nc").reset_index(drop=True)

nc = r.nc.values
y = r.pi_ch.values
med_nc = float(np.median(nc))
UD = np.logspace(-12, -2, 6000)

def curve(u, ud):
    return 4 * u * MU / (1 + 4 * u * ud)

def weights(gamma):
    w = (nc / med_nc) ** gamma
    return w / w.sum()

def fit(nc_, y_, gamma, tau, med=med_nc):
    w = ((nc_ / med) ** gamma)
    w = w / w.sum()
    f = curve(nc_[:, None], UD[None, :])
    res = y_[:, None] - f
    loss = np.sum(w[:, None] * np.maximum(tau * res, (tau - 1) * res), axis=0)
    ud = UD[np.argmin(loss)]
    return ud, float(np.sum(w[y_ > curve(nc_, ud)]))

GAMMAS = [0.0, 0.25, 0.5, 0.75, 1.0]
TAUS = [0.5, 0.75, 0.9, 0.95, 0.99]   # tau=1 excluded: flat-loss artifact

rows = []
for g in GAMMAS:
    w = weights(g)
    ess = 1.0 / np.sum(w ** 2)
    for t in TAUS:
        ud, fa = fit(nc, y, g, t)
        ww = np.sort(w)[::-1]
        rows.append({"gamma": g, "tau": t, "ess_species": ess,
                     "top1_weight_share": float(ww[0]),
                     "top5_weight_share": float(ww[:5].sum()),
                     "u_delta": ud, "ceiling_ws": MU / ud,
                     "ceiling_total": (MU / ud) / F_CH,
                     "weighted_frac_above": fa, "n_species": len(nc)})
res = pd.DataFrame(rows)

# leave-one-out over the highest-census species (gamma=0.25, tau=0.99)
order = np.argsort(-nc)
jack = []
for k in range(8):
    m = np.ones(len(nc), bool); m[order[k]] = False
    ud, _ = fit(nc[m], y[m], 0.25, 0.99)
    jack.append({"subset": "jackknife_drop", "gamma": 0.25, "tau": 0.99,
                 "dropped": r.species_full.iloc[order[k]],
                 "dropped_nc": nc[order[k]],
                 "u_delta": ud, "ceiling_ws": MU / ud,
                 "ceiling_total": (MU / ud) / F_CH, "ess_species": np.nan,
                 "weighted_frac_above": np.nan, "n_species": len(nc) - 1})
# bootstrap of the high-census tail
rng = np.random.default_rng(7)
boot = []
top = order[:40]
for g in GAMMAS:
    vals = []
    for _ in range(400):
        s = rng.choice(top, len(top), replace=True)
        ud, _ = fit(nc[s], y[s], g, 0.99)
        vals.append(MU / ud)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    boot.append({"subset": "bootstrap_top40", "gamma": g, "tau": 0.99,
                 "u_delta": MU / np.median(vals), "ceiling_ws": np.median(vals),
                 "ceiling_total": np.median(vals) / F_CH,
                 "ci_lo_ws": lo, "ci_hi_ws": hi,
                 "ess_species": 1.0 / np.sum(weights(g) ** 2),
                 "weighted_frac_above": np.nan, "n_species": len(top)})
out = pd.concat([res, pd.DataFrame(jack), pd.DataFrame(boot)], ignore_index=True)
out.to_csv(TSV, sep="\t", index=False)

head = res[(res.gamma == 0.25) & (res.tau == 0.99)].iloc[0]
b025 = [b for b in boot if b["gamma"] == 0.25][0]
print(res.pivot_table(index="tau", columns="gamma", values="ceiling_ws").round(4).to_string())
print(f"\nheadline (gamma=0.25, tau=0.99): u_delta={head.u_delta:.3g}, "
      f"W/S ceiling {head.ceiling_ws:.4f}, total {(head.ceiling_ws)/F_CH:.4f}; "
      f"ESS {head.ess_species:.0f}; bootstrap 95% CI [{b025['ci_lo_ws']:.4f}, "
      f"{b025['ci_hi_ws']:.4f}]")
print("jackknife range:", round(min(j['ceiling_ws'] for j in jack), 4),
      "-", round(max(j['ceiling_ws'] for j in jack), 4))
print(f"measured central W/S {MEAS_CENTRAL_WS} -> fitted/central = "
      f"{head.ceiling_ws/MEAS_CENTRAL_WS:.2f}x")

# ------------------------------ figure ------------------------------
fig = plt.figure(figsize=(14.4, 5.9))
gs = fig.add_gridspec(1, 3, width_ratios=[1.5, 1.0, 0.9], wspace=0.28)
ax, ax2, ax3 = (fig.add_subplot(gs[0, i]) for i in range(3))

w = weights(0.25)
wn = w / w.max()
over_neutral = y > 4 * nc * MU
ax.scatter(nc[~over_neutral], y[~over_neutral], s=10 + 55 * wn[~over_neutral],
           alpha=0.25 + 0.65 * wn[~over_neutral], color="#4477aa",
           edgecolors="none", label="equilibrated-weight species")
ax.scatter(nc[over_neutral], y[over_neutral], s=26, facecolors="none",
           edgecolors="#cc3311", linewidths=0.8,
           label=f"$\\pi_{{GC-ch}}>4N_c\\mu$ ({over_neutral.sum()})")
u_line = np.logspace(np.log10(nc.min()), np.log10(nc.max()), 500)
ax.plot(u_line, curve(u_line, head.u_delta), color="black", lw=2.6,
        label=f"weighted fit (γ=0.25, τ=0.99): W/S ceiling {head.ceiling_ws:.4f}")
ax.axhline(head.ceiling_ws, color="black", ls=":", lw=1.0)
neut = 4 * u_line * MU
YLO, YHI = 1.4e-5, 3e-2
neut_vis = np.where((neut >= YLO) & (neut <= YHI), neut, np.nan)
ax.plot(u_line, neut_vis, color="#999999", lw=1.1, ls="--",
        label="neutral $4N_c\\mu$ (leaves the top of the frame)")
labels = [(order[0], (-6, 10)), (order[1], (-46, -16)), (order[2], (-52, 14))]
for i, off in labels:
    ax.annotate(r.species_full.iloc[i].split("(")[0].strip(),
                xy=(nc[i], y[i]), xytext=off, textcoords="offset points",
                fontsize=7.2, color="#333333",
                arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6))
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(YLO, YHI)
ax.set_xlabel("actual census size $N_c$")
ax.set_ylabel("core $\\pi_{GC-ch}$ (W/S stratum)")
ax.set_title("A.  Census-weighted upper-quantile fit")
ax.legend(fontsize=6.8, loc="lower right", framealpha=0.93)

for g, mk in zip(GAMMAS, ["o", "s", "^", "v", "D"]):
    sub = res[res.gamma == g]
    ax2.plot(sub.tau, sub.ceiling_ws, marker=mk, ms=5, lw=1.5,
             label=f"γ={g} (ESS {sub.ess_species.iloc[0]:.0f})")
ax2.axhspan(0.004, 0.018, color="#76b7b2", alpha=0.16,
            label="measured W/S range")
ax2.axhline(MEAS_CENTRAL_WS, color="#76b7b2", ls="--", lw=1.3,
            label=f"measured central {MEAS_CENTRAL_WS}")
ax2.axhline(CAP_IMPLIED_WS, color="#cc3311", ls=":", lw=1.3,
            label=f"cap-implied {CAP_IMPLIED_WS}")
ax2.set_xlabel("upper-quantile level τ")
ax2.set_ylabel("implied W/S ceiling $\\mu/(u\\delta)$")
ax2.set_title("B.  Stability across weighting and τ")
ax2.legend(fontsize=6.6, loc="lower left", framealpha=0.93)

cis = [(b["gamma"], b["ceiling_ws"], b["ci_lo_ws"], b["ci_hi_ws"],
        b["ess_species"]) for b in boot]
xs = np.arange(len(cis))
ax3.errorbar(xs, [c[1] for c in cis],
             yerr=[[c[1] - c[2] for c in cis], [c[3] - c[1] for c in cis]],
             fmt="o", ms=6, capsize=5, color="#333333", lw=1.5)
ax3.axhspan(0.004, 0.018, color="#76b7b2", alpha=0.16)
ax3.axhline(MEAS_CENTRAL_WS, color="#76b7b2", ls="--", lw=1.2)
ax3.set_xticks(xs)
ax3.set_xticklabels([f"{c[0]}\nESS {c[4]:.0f}" for c in cis], fontsize=7.4)
ax3.set_xlabel("weight exponent γ")
ax3.set_ylabel("W/S ceiling (95% CI)")
ax3.set_title("C.  High-census bootstrap")
ax3.set_ylim(0.003, 0.020)

fig.suptitle("A census-weighted upper-quantile fit puts the W/S ceiling at "
             f"{head.ceiling_ws:.4f} (uδ = {head.u_delta:.2g} at μ = $10^{{-8}}$)",
             fontsize=12.5)
fig.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"\nwrote {OUT}\nwrote {TSV}")
