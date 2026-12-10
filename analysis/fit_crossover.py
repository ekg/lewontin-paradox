#!/usr/bin/env python3
"""Fit the smooth crossover function H(N) = 4*N*mu/(1 + 2*N*u*delta) to
the data: Buffalo's 172 compiled taxa and the VGP-500 survey (279 species
with census values). One free parameter: the crossover N* = 1/(2*u*delta)
(mu fixed at 1e-8). Reports fitted N*, the implied u*delta, and compares
with the sampled range and the measured-parameter band.
"""
import csv
import math
from pathlib import Path
from scipy.optimize import curve_fit

REPO = Path(__file__).resolve().parent.parent
MU = 1e-8

def key_of(s):
    w = s.lower().replace("(", " ").replace(")", " ").split()
    return w[0] + "_" + w[1] if len(w) >= 2 else None

def crossover_log(x_log, log10_ncstar):
    """H(N) in log10 form: x_log = log10 N; log10_ncstar = log10 crossover."""
    n = 10**x_log
    nstar = 10**log10_ncstar
    return math.log10(4 * MU * n / (1 + n / nstar))

# --- Buffalo ---
xs, ys = [], []
with open(REPO / "analysis/data/buffalo/combined_data.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            x = float(r["pred_log10_N"]); y = math.log10(float(r["diversity"]))
        except (ValueError, TypeError):
            continue
        xs.append(x); ys.append(y)
popt, _ = curve_fit(crossover_log, xs, ys, p0=[10.0])
fit_star = 10**popt[0]
fit_ud = 1/(2*fit_star)
print(f"Buffalo (n={len(xs)}): fitted crossover log10 N* = {popt[0]:.2f} (N* = {fit_star:.3g}), implied u*delta = {fit_ud:.3g}")

# --- VGP survey: pi vs Nc (279 species) ---
xs, ys = [], []
with open(REPO / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            x = math.log10(float(r["nc_value"])); y = math.log10(float(r["pi_snv"]))
        except (ValueError, TypeError):
            continue
        xs.append(x); ys.append(y)
popt, _ = curve_fit(crossover_log, xs, ys, p0=[10.0])
fit_star = 10**popt[0]
fit_ud = 1/(2*fit_star)
print(f"VGP survey (n={len(xs)}): fitted crossover log10 N* = {popt[0]:.2f} (N* = {fit_star:.3g}), implied u*delta = {fit_ud:.3g}")
print(f"  sampled log10 Nc range: [{min(xs):.2f}, {max(xs):.2f}] -> crossover {'above' if fit_star > 10**max(xs) else 'within'} the sampled range")
