#!/usr/bin/env python3
# Main-text Figure 4 (replaces the old crossover-fit fig13): the plateau
# and its limit on the census axis.
#
# Panel A: log10 pi(SNV) vs log10 actual census size, all species with
#          census (flagged species marked), the core-strata limit
#          pi_total <= 0.0165 as ONE flat line.
#          No scenario band, no neutral line, no crossover fit: the
#          envelope is flat (analysis/envelope_fit.R), the limit is flat.
# Panel B: pi by GC stratum vs census. Neutral statement: both strata
#          are elevated at the frontier and the per-stratum maxima are
#          approximately flat across census (frontier pi_ch spans
#          0.0112-0.0142; caps 0.0127 / 0.0038). Frontier species labeled.
#
# Caps, approach profile, and the u*delta inversion come from
# analysis/limit_fit.R (outputs: swdef_audit/limit_fit.tsv,
# udelta_space.tsv). u*delta implied by cap_ch: mu/0.0127 =
# 7.9e-7 at mu=1e-8 (the cap-implied value; the measured-parameter
# central is 1.40e-6, full range implied u*delta 5.56e-7-2.50e-6).
#
# Data: species strata recomputed from counts
#       (variant_classes/species_rates_from_counts.tsv; the legacy
#       all.tsv header is drift-scrambled, see limit_fit.R docstring),
#       census + class from the primary dataset, screen flags from
#       swdef_audit/species_survey_protocol.tsv.
from pathlib import Path
import math
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DS    = ROOT / "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
RATES = ROOT / "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
FLAGS = ROOT / "results/vgp500/v1/swdef_audit/species_survey_protocol.tsv"
OUT   = ROOT / "results/vgp500/v1/figs/fig13_pi_vs_real_nc.png"

CAP_TOT, CAP_CH, CAP_CO = 0.0165, 0.0127, 0.0038

def key_of(s):
    w = "".join(c for c in s.lower().replace("(", " ").replace(")", "") if c.isalnum() or c == " ").split()
    return "_".join(w[:2])

ds = pd.read_csv(DS, sep="\t", dtype=str)
ds = ds[ds["species"] != "?"]
ds["k2"] = ds["species"].map(key_of)
ds["nc"] = pd.to_numeric(ds["nc_value"], errors="coerce")
lu = ds.dropna(subset=["nc"]).drop_duplicates("k2").set_index("k2")

r = pd.read_csv(RATES, sep="\t")
r["k2"] = r["species"].map(key_of)
r = r[r["k2"].isin(lu.index)].copy()
r["nc"] = lu.loc[r["k2"], "nc"].values
r["class"] = lu.loc[r["k2"], "class"].values
# CORE strata (junk excluded): pi_co = pi_core/(1+ratio_core), pi_ch = rest
r["pi_co"] = r["pi_core"] / (1 + r["ratio_core"])
r["pi_ch"] = r["pi_core"] - r["pi_co"]

fl = pd.read_csv(FLAGS, sep="\t")
fl["k2"] = fl["species"].map(key_of)
flagmap = fl.set_index("k2")["flag"].to_dict()
r["flag"] = r["k2"].map(flagmap)
r["pi_total"] = r["pi_ch"] + r["pi_co"]
r["lnc"] = r["nc"].map(math.log10)

POOL = {"actinopterygii": "Fishes", "teleostei": "Fishes", "chondrostei": "Fishes",
        "holostei": "Fishes", "actinopteri": "Fishes", "elasmobranchii": "Fishes",
        "mammalia": "Mammalia", "aves": "Aves", "reptilia": "Reptilia",
        "squamata": "Reptilia", "testudines": "Reptilia", "amphibia": "Amphibia"}
COLS = {"Fishes": "#2b83ba", "Mammalia": "#d7191c", "Aves": "#fdae61",
        "Reptilia": "#7b3294", "Amphibia": "#008837", "Other": "#999999"}
r["clade"] = r["class"].str.lower().map(POOL).fillna("Other")

fig, (axA, axB) = plt.subplots(1, 2, figsize=(13.5, 5.6))

# ---- Panel A: the plateau and its flat limit ----
scr = r[r["flag"].fillna(0) != 1]
flg = r[r["flag"].fillna(0) == 1]
for cl in ["Fishes", "Mammalia", "Aves", "Reptilia", "Amphibia", "Other"]:
    s = scr[scr["clade"] == cl]
    axA.scatter(s["lnc"], s["pi_total"].map(math.log10), s=14, alpha=0.65,
                color=COLS[cl], label=f"{cl} ({len(s)})", edgecolors="none")
axA.scatter(flg["lnc"], flg["pi_total"].map(math.log10), s=13, alpha=0.5,
            facecolors="none", edgecolors="#555555", linewidths=0.7,
            label=f"screen-flagged ({len(flg)})")
axA.axhline(math.log10(CAP_TOT), color="black", ls="--", lw=1.6)
axA.annotate(f"limit: core π ≤ {CAP_TOT:.4f}\n(no species above; 1% within 10%)",
             xy=(2.2, math.log10(CAP_TOT)), xytext=(2.2, math.log10(CAP_TOT) + 0.25),
             fontsize=9, ha="left")
axA.set_xlabel("log$_{10}$ actual census size $N_c$")
axA.set_ylabel("log$_{10}$ within-individual π (SNV)")
axA.set_title(f"A.  The plateau is bounded: π vs census, n={len(r)}")
axA.legend(fontsize=7.5, loc="lower right", framealpha=0.9)

# ---- Panel B: the two-cap decomposition ----
axB.scatter(scr["lnc"], scr["pi_ch"], s=13, alpha=0.6, color="#d7191c",
            edgecolors="none", label="π GC-changing (gBGC stratum)")
axB.scatter(scr["lnc"], scr["pi_co"], s=13, alpha=0.6, color="#666666",
            edgecolors="none", label="π GC-conserving")
axB.axhline(CAP_CH, color="#d7191c", ls="--", lw=1.4)
axB.axhline(CAP_CO, color="#666666", ls=":", lw=1.2)
axB.annotate(f"π$_{{GC-ch}}$ cap {CAP_CH:.4f}  →  uδ = 7.9×10⁻⁷ (μ = 10⁻⁸)",
             xy=(2.2, CAP_CH), xytext=(2.2, CAP_CH + 0.0012), fontsize=9, color="#d7191c")
axB.annotate(f"π$_{{GC-co}}$ cap {CAP_CO:.4f}", xy=(2.2, CAP_CO),
             xytext=(2.2, CAP_CO + 0.0012), fontsize=9, color="#666666")
front = ["Electrona antarctica", "Mantella aurantiaca", "Peromyscus maniculatus",
         "Tachyglossus aculeatus", "Spea bombifrons", "Sardina pilchardus"]
for sp in front:
    s = scr[scr["species"].str.startswith(sp)]
    for _, row in s.iterrows():
        axB.annotate(sp.split()[0], xy=(row["lnc"], row["pi_ch"]),
                     xytext=(3, 3), textcoords="offset points", fontsize=7.5)
axB.set_xlabel("log$_{10}$ actual census size $N_c$")
axB.set_ylabel("within-individual π (SNV)")
axB.set_title("B.  π by GC stratum: both elevated at the frontier; maxima ≈ flat across census")
axB.legend(fontsize=7.5, loc="upper right", framealpha=0.9)

fig.suptitle("Lewontin's Plateau and its limit: the ceiling binds at every census size, "
             "approached by few, occupied by none", fontsize=12, y=1.00)
fig.tight_layout()
fig.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"wrote {OUT}")
print(f"n={len(r)} (screened {len(scr)}, flagged {len(flg)}); caps tot/ch/co = "
      f"{CAP_TOT}/{CAP_CH}/{CAP_CO}")
