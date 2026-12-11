#!/usr/bin/env python3
"""fig16: distribution of pi among species with actual Nc > 1e7.

Reads the corrected primary dataset (analysis_dataset_primary_swdef.tsv:
pi_snv replaced by the SweepGA-default survey protocol pi, clean-core for
flagged species) and renders the high-census pi distribution against the
saturation band mu/(u*delta), corrected genic normalization (band [0.0035, 0.0090], central
0.011). Reproducible replacement for the in-session original.
"""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DS = Path(__file__).resolve().parent.parent / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
OUT = Path("/moosefs/erikg/lewontin-paradox/results/vgp500/v1/figs/fig16_nc_floor_pileup.png")

BAND_LO, BAND_HI, CENTRAL = 0.0048, 0.0216, 0.0085  # total-pi face: W/S [0.004,0.018] / median f_ch 0.8347
NC_MIN = 1e7

pis = []
with open(DS) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            nc = float(r["nc_value"])
            pi = float(r["pi_snv"])
        except (ValueError, TypeError):
            continue
        if nc > NC_MIN and pi > 0:
            pis.append(pi)

fig, ax = plt.subplots(figsize=(8.5, 5.2))
logs = [math.log10(p) for p in pis]
# bins must span the DATA, not a guessed range; derive from the data itself
lo, hi = max(-4.5, min(logs) - 0.1), min(0.0, max(logs) + 0.1)
nbins = 40
edges = [lo + i * (hi - lo) / nbins for i in range(nbins + 1)]
counts, _, _ = ax.hist(logs, bins=edges, color="#4477aa", alpha=0.8, edgecolor="white")
assert counts.sum() > 0, "histogram is EMPTY: bins do not cover the data"
print(f"  histogram data check: {int(counts.sum())} points in range [{lo:.2f},{hi:.2f}], "
      f"{int((counts > 0).sum())} occupied bins, max count {int(counts.max())}")
ax.axvspan(math.log10(BAND_LO), math.log10(BAND_HI), color="#76b7b2", alpha=0.18,
           label=f"measured-parameter ceiling band [{BAND_LO:.4f}\u2013{BAND_HI:.4f}]")
ax.axvline(math.log10(CENTRAL), color="#76b7b2", ls="--", lw=1.4,
           label=f"central ceiling {CENTRAL:.4f}")
above = sum(p > BAND_HI for p in pis)
ax.set_xlabel(r"$\log_{10}$ within-species $\pi$ (SNV)")
ax.set_ylabel("species count")
ax.set_title(f"π among species with actual Nc > 1e7 (n={len(pis)}; {above} above the band)")
ax.legend(fontsize=9, loc="upper left")
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print(f"wrote {OUT} (n={len(pis)}, {above} above band)")
