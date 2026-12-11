#!/usr/bin/env python3
"""Central figure: the neutral-plus-gBGC expectation fitted against census size.

The theory curve is the one-parameter neutral-plus-gBGC expectation
H(N; u*delta) = 4*N*mu / (1 + 4*N*u*delta), plotted against census size
with N := N_c (the only exogenous size axis; see the Ne-vs-Nc
compression figure).  N_e >> N_c is not assumed -- N_c is substituted
because the pi-derived N_e is circular for a pi response.

FACE CONVENTION (committed, matches limit_fit.R / the Lean ceiling):
H(N) = 4*N*mu/(1 + 4*N*u*delta) is the W/S-STRATUM diversity under
neutral+gBGC (Lean: wsDiversityWeak/Strong). The theory bounds the W/S
stratum only (the GC-conserving stratum is untouched by gBGC), so the
one-sided fit is run on pi_ch:  H(N_c) >= pi_ch,i. The fit is reported
on the W/S FACE ONLY. Total equivalents of envelope claims are
SPECIES-SPECIFIC (the binding species's own total pi), never a constant
share, because a single share cannot convert a W/S bound into a total
bound (frontier diversity shares: Spea 0.7706, Electrona 0.7469,
Peromyscus 0.8386). The median diversity share 0.8347 (pi_ch/pi_total
over the 275 census species; the old 0.76 was the composition-null
substitution fraction, a different quantity) is used only for
DESCRIPTIVE CENTRAL equivalents. The empirical total limit L = 0.0165
stands directly (measured, not converted).

THE FIT. For a fixed mu the curve is strictly decreasing in u*delta for
every N. The tightest curve that puts every point of a chosen set at or
below it therefore has the LARGEST admissible u*delta:

    u*delta_max(N_c) = mu/pi_ch,i - 1/(4 N_c,i)
    u*delta_fit      = min_i u*delta_max(N_c,i).

Consequently the all-census fit is infeasible whenever any species has
pi_ch,i > 4 N_c,i mu (i.e. its W/S stratum alone exceeds neutral at
N_e := N_c -- N_e >> N_c at small census; the Ne-vs-Nc compression):
20 screened species are in that condition with mu = 1e-8, led by
corroboree frog (N_c = 100, pi_ch ~ 0.0011 vs neutral 4e-6; implied
N_e ~ 3e4).  No positive u*delta can cap all species at mu = 1e-8 on
the N_e := N_c substitution. This is a failure of the SUBSTITUTION,
not of the ceiling: the ceiling bounds via N_e, never via N_c.
The figure plots every point, marks the infeasible witnesses, and
reports the feasible high-census fit (N_c >= 1e7) with its binding
point (deer mouse, pi_ch = 0.01215, u*delta = 8.23e-7 -- the same
~1.7x height tension as the committed budget's cap-implied 7.9e-7 vs
measured central 1.40e-6).

Panel B is a separate object: a FREE-mu, free-u*delta EMPIRICAL
envelope of core pi_total of the same functional form (asymptote A,
half-saturation K). It is not the theory curve; it recovers the
empirical limit (A = 0.01646 ~ L = 0.0165) at a formal parameter cost
(mu ~ 400x measured, u*delta ~ 170x central). EPISTEMICS: A is
essentially the sample maximum by construction, so the free fit is a
NON-IDENTIFIABILITY demonstration (the form can match the height at
absurd parameter values), not independent support for the height; the
high-census constrained fit is a descriptive one-sided envelope on the
SUBSTITUTED axis (N_e := N_c), not a theory test. Its labels use the
total face with the ch-share = f_ch * A (correct direction for a
total-face asymptote).

Outputs:
  results/vgp500/v1/figs/fig_central_gbgc_fit.png
  results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv
"""
from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DS = ROOT / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
RATES = ROOT / "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
FLAGS = ROOT / "results/vgp500/v1/swdef_audit/species_survey_protocol.tsv"
OUT = ROOT / "results/vgp500/v1/figs/fig_central_gbgc_fit.png"
TSV = ROOT / "results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv"
MU = 1e-8
F_CH = 0.8347   # median diversity share pi_ch/pi_total
THRESHOLDS = [1e4, 1e5, 1e6, 1e7, 1e8]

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
r["pi_total"] = pi_core
r["pi_ch"] = pi_core - pi_core / (1 + ratio_core)   # the theory's stratum
fl = pd.read_csv(FLAGS, sep="\t")
fl["k2"] = fl.species.map(key_of)
fm = fl.drop_duplicates("k2").set_index("k2").flag.to_dict()
r["flag"] = r.k2.map(fm).fillna(0)
r["ud_max"] = MU / r.pi_ch - 1 / (4 * r.nc)
r["neutral"] = 4 * r.nc * MU
r = r.sort_values("nc").reset_index(drop=True)

def curve(nc, ud):
    return 4 * nc * MU / (1 + 4 * nc * ud)

def fit_subset(d):
    """Tightest one-parameter envelope: largest u*delta with all pi <= curve."""
    i = d.ud_max.idxmin()
    ud = d.loc[i, "ud_max"]
    out = {"u_delta": ud, "binding_species": d.loc[i, "species_full"],
           "binding_nc": d.loc[i, "nc"], "binding_pi": d.loc[i, "pi_ch"],
           "binding_pi_total": d.loc[i, "pi_total"]}
    if ud > 0:
        f = curve(d.nc.values, ud)
        # W/S FACE ONLY is the fitted object. binding_pi_total is the
        # SPECIES-SPECIFIC total equivalent of the envelope touch-point;
        # NO constant share converts a W/S bound into a total bound.
        out.update(ceiling_ws=MU / ud,
                   max_ratio=float(np.max(d.pi_ch.values / f)),
                   mean_log_slack=float(np.mean(np.log(f / d.pi_ch.values))),
                   n_binding=int(np.sum(np.isclose(d.pi_ch.values, f,
                                                   rtol=1e-6, atol=1e-12))))
    else:
        out.update(ceiling_total=np.nan, ceiling_ws=np.nan, max_ratio=np.nan,
                   mean_log_slack=np.nan, n_binding=0)
    return out

rows = []
for subset, d in [("all", r), ("screened", r[r.flag != 1])]:
    for thr in [0] + THRESHOLDS:
        dd = d[d.nc >= thr] if thr else d
        if len(dd) == 0:
            continue
        out = fit_subset(dd)
        out.update(subset=subset, nc_min=thr, n=len(dd), mu=MU)
        rows.append(out)
res = pd.DataFrame(rows)
res.to_csv(TSV, sep="\t", index=False)

# Fit used in figure: screened, high-census feasible range.
fit = res[(res.subset == "screened") & (res.nc_min == 1e7)].iloc[0]
ud_fit = fit.u_delta
high = r[(r.flag != 1) & (r.nc >= 1e7)]
viol = r[r.ud_max <= 0]
print(res[["subset","nc_min","n","u_delta","ceiling_ws","ceiling_total",
           "binding_species","binding_pi_total","max_ratio"]].to_string(index=False))
print(f"\nfigure fit (W/S face): u*delta = {ud_fit:.4g}, W/S ceiling {fit.ceiling_ws:.4g}, "
      f"binding {fit.binding_species} (its own total pi = {fit.binding_pi_total:.4g} "
      f"-- species-specific equivalent; no constant-share conversion)")
n_scr = int(((r.pi_ch > 4*r.nc*MU) & (r.flag != 1)).sum())
print(f"pi_ch > 4*Nc*mu (substitution-infeasible): {len(viol)} all / {n_scr} screened")
# authoritative witness table (pi_ch face) — replaces the earlier draft's
# total-face central_bound_violators.tsv (different schema, do not cite)
VT = ROOT / "results/vgp500/v1/swdef_audit/central_bound_violators.tsv"
vt = viol[["species_full", "class", "nc", "pi_ch", "neutral", "flag"]].copy()
vt["implied_Ne"] = vt.pi_ch / (4 * MU)
vt = vt.rename(columns={"species_full": "species"})
vt.to_csv(VT, sep="\t", index=False)
print(f"wrote witness table {VT} (pi_ch face, n={len(vt)})")

# ---- free-mu all-point envelope (diagnostic only; not drawn) --------
from scipy.optimize import differential_evolution
def free_mu_fit(d, mode="log"):
    nc = d.nc.values; y = d.pi_total.values
    def A_of(logK):
        K = 10 ** logK
        return np.max(y * (1 + K / nc))
    def obj(logK):
        K = 10 ** logK; A = A_of(logK); f = A * nc / (K + nc)
        return np.mean(np.log(f / y)) if mode == "log" else np.mean(f - y)
    res = differential_evolution(lambda z: obj(z[0]), [(-2, 16)], seed=3,
                                 tol=1e-11, polish=True)
    logK = res.x[0]; K = 10 ** logK; A = A_of(logK)
    f = A * nc / (K + nc)
    return {"A_total": A, "K": K, "u_delta": 1 / (4 * K),
            "mu": A / (4 * K), "mean_log_slack": np.mean(np.log(f / y)),
            "max_ratio": np.max(y / f),
            "binding": d.loc[np.argmax(y * (1 + K / nc)), "species_full"]}

free = free_mu_fit(r)
print(f"free-mu all-point envelope (diagnostic): A={free['A_total']:.6g}, "
      f"K={free['K']:.6g}, mu={free['mu']:.4g}, "
      f"u*delta={free['u_delta']:.4g}, binding={free['binding']}")
# nonviolator all-census fit, computed (not hardcoded): even after
# dropping the substitution-infeasible witnesses, the tight global
# u*delta stays far below the measured central -- mid-census species
# constrain it, so the N_c substitution does not rescue a global fit.
nv = r[r.ud_max > 0]
nv_fit = fit_subset(nv)
free_rows = [
    {"subset": "all_free_mu", "nc_min": 0, "n": len(r),
     "u_delta": free["u_delta"], "mu": free["mu"],
     "ceiling_total": free["A_total"],
     "ceiling_ws": F_CH * free["A_total"],   # descriptive total-face back-conversion
     "binding_species": free["binding"],
     "max_ratio": free["max_ratio"]},
    {"subset": "nonviolators", "nc_min": 0, "n": len(nv),
     "u_delta": nv_fit["u_delta"], "mu": MU,
     "ceiling_ws": nv_fit.get("ceiling_ws", np.nan),
     "binding_pi_total": nv_fit.get("binding_pi_total", np.nan),
     "binding_species": nv_fit["binding_species"],
     "binding_nc": nv_fit.get("binding_nc", np.nan),
     "binding_pi": nv_fit.get("binding_pi", np.nan),
     "max_ratio": nv_fit.get("max_ratio", np.nan)}]
res = pd.concat([res, pd.DataFrame(free_rows)], ignore_index=True)
res = res[["subset", "nc_min", "n", "u_delta", "mu", "ceiling_ws",
           "ceiling_total", "binding_species", "binding_nc", "binding_pi",
           "binding_pi_total", "max_ratio", "mean_log_slack", "n_binding"]]
res.to_csv(TSV, sep="\t", index=False)
print(f"nonviolator all-census fit: u*delta={nv_fit['u_delta']:.3g}, "
      f"binding {nv_fit['binding_species']}")

# ------------------------------- figure -------------------------------
CL = {"Aves": "#ee6677", "Mammalia": "#cc3311", "Actinopterygii": "#4477aa",
      "Teleostei": "#4477aa", "Elasmobranchii": "#228833", "Reptilia": "#aa3377",
      "Squamata": "#aa3377", "Testudines": "#aa3377", "Amphibia": "#99ddff",
      "Chondrostei": "#228833", "Holostei": "#228833", "Myxini": "#bbbbbb",
      "Petromyzonti": "#bbbbbb"}
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.8))

def scatter_all(ax):
    for cl in sorted(r["class"].dropna().unique()):
        s = r[r["class"] == cl]
        ax.scatter(s.nc, s.pi_ch, s=15, alpha=0.6,
                   color=CL.get(cl, "#888888"), edgecolors="none", label=cl)

nc_line = np.logspace(math.log10(r.nc.min()), math.log10(r.nc.max()), 600)
scatter_all(ax)
ud_hi = res[(res.subset == "screened") & (res.nc_min == 1e7)].iloc[0].u_delta
ax.plot(nc_line, curve(nc_line, ud_hi), color="black", lw=2.3,
        label=f"$N_c\\geq10^7$ fit: $u\\delta$={ud_hi:.3g}, W/S ceiling "
              f"{MU/ud_hi:.6f}")
viol = r[r.ud_max <= 0]
ax.scatter(viol.nc, viol.pi_ch, s=32, facecolors="none",
           edgecolors="#cc3311", linewidths=0.9,
           label=f"π$_{{GC-ch}}$ > 4$N_c$μ ({len(viol)}), no global fit "
                 f"($N_e \\neq N_c$)")
witness = viol[viol.species_full.str.contains("Pseudophryne", na=False)]
if len(witness):
    w = witness.iloc[0]
    ax.annotate("corroboree frog\n($N_e \\gg N_c$)",
                xy=(w.nc, w.pi_ch),
                xytext=(30, -34), textcoords="offset points", fontsize=7.5,
                color="#cc3311",
                arrowprops=dict(arrowstyle="-", color="#cc3311", lw=0.7))
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("actual census size $N_c$")
ax.set_ylabel("core π$_{GC-ch}$ (the W/S stratum)")
ax.set_title("A.  No single $u\\delta$ caps all species ($N_e := N_c$)")
ax.legend(fontsize=6.7, loc="lower right", framealpha=0.92)

A = free["A_total"]; K = free["K"]
for cl in sorted(r["class"].dropna().unique()):
    sc = r[r["class"] == cl]
    ax2.scatter(sc.nc, sc.pi_total, s=15, alpha=0.6,
                color=CL.get(cl, "#888888"), edgecolors="none")
ax2.plot(nc_line, A * nc_line / (K + nc_line), color="black", lw=2.4,
         label=f"free-μ envelope: A={A:.4g}, K={K:.0f}")
ax2.axhline(A, color="#228833", ls="--", lw=1.2,
            label=f"total asymptote A = {A:.4g} (≈ the empirical limit)")
ax2.set_xscale("log"); ax2.set_yscale("log")
ax2.set_xlabel("actual census size $N_c$")
ax2.set_ylabel("core π (total)")
ax2.set_title("B.  Free-μ envelope of total π — non-identifiability, not support")
ax2.text(0.03, 0.03,
         f"μ = {free['mu']:.2g}  (≈{free['mu']/1e-8:.0f}× $10^{{-8}}$)\n"
         f"uδ = {free['u_delta']:.2g}  (≈{free['u_delta']/1.4e-6:.0f}× cited central)\n"
         f"W/S = 0.835·A = {F_CH*A:.4g} (median share)",
         transform=ax2.transAxes, fontsize=8.2, va="bottom",
         bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#999999", alpha=0.92))
ax2.legend(fontsize=7.5, loc="lower left", framealpha=0.92)

fig.suptitle("Neutral+gBGC W/S expectation against $N_c$ — the fit and its domain",
             fontsize=12)
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print(f"wrote {OUT}\nwrote {TSV}")
