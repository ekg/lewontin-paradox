#!/usr/bin/env python3
"""P1 on the REAL census axis: pi vs log10(Nc) for species with actual Nc.

Uses census/nc_master.tsv (Callaghan 2021 birds, Greenspoon 2023 mammals,
IUCN-assessment text extraction via exa). Pre-registered P1 test, now on the
axis it was designed for: rising-then-plateau in log10(Nc), with the
high-Nc segment slope tested against zero, and the plateau level against the
2*mu/(u*delta) floor band.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy import stats

DATA = Path("/moosefs/erikg/vgp/pri_alt/results")
CENSUS = Path("/moosefs/erikg/vgp/pri_alt/census")
OUT = Path("/moosefs/erikg/lewontin-paradox/results/vgp500/v1")

MU_GRID = (5e-9, 1e-8, 2e-8)
U_GRID = (3e-6, 1e-5, 3e-5)
DELTA_GRID = (0.05, 0.18, 0.50)

def normalize_class(c):
    c = (c or "").split()[0]
    if c in ("Mammalia",): return "Mammalia"
    if c in ("Aves",): return "Aves"
    if c in ("Actinopterygii","Teleostei","Actinopteri","Chondrostei","Holostei","Elasmobranchii","Holocephali","Petromyzonti","Myxini","Sarcopterygii","Dipneusti","Coelacanthi"): return "Fishes"
    if c in ("Reptilia","Squamata","Testudines","Lepidosauria"): return "Reptilia"
    if c in ("Amphibia","Batrachia","Lissamphibia"): return "Amphibia"
    return "Other"

def load_primary_with_nc():
    rows = []
    with open(DATA / "analysis_dataset_primary.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["nc_value"] == "NA": continue
            rows.append({"species": r["species"], "pi": float(r["pi_snv"]),
                         "nc": float(r["nc_value"]), "cls": normalize_class(r["class"])})
    return rows

def segment_fit(x, y, min_side=14):
    best = None
    for x0 in np.quantile(x, np.linspace(0.15, 0.85, 141)):
        if x.min() >= x0 or x.max() <= x0: continue
        left = x < x0
        if left.sum() < min_side or (~left).sum() < min_side: continue
        X = np.column_stack([np.ones_like(x), x - x0, np.maximum(x - x0, 0)])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        rss = float(np.sum((y - X @ beta) ** 2))
        if best is None or rss < best["rss"]:
            best = {"rss": rss, "x0": float(x0), "b": float(beta[1]), "g": float(beta[2])}
    if best is None: return None
    n = len(x)
    dm = np.maximum(x - best["x0"], 0)
    X = np.column_stack([np.ones_like(x), x - best["x0"], dm])
    XtXi = np.linalg.inv(X.T @ X)
    s2 = best["rss"] / max(n - 5, 1)
    se_b = math.sqrt(s2 * XtXi[1,1]); se_bg = math.sqrt(s2 * (XtXi[1,1]+XtXi[2,2]+2*XtXi[1,2]))
    best.update(se_b=se_b, se_bg=se_bg,
                p_b=2*stats.t.sf(abs(best["b"]/se_b), max(n-5,1)),
                p_bg=2*stats.t.sf(abs((best["b"]+best["g"])/se_bg), max(n-5,1)))
    return best

def aic(rss, n, k): return n*math.log(rss/n) + 2*k

def compare(x, y, label, lines):
    n = len(x)
    lin = stats.linregress(x, y)
    rss_lin = float(np.sum((y-(lin.intercept+lin.slope*x))**2))
    seg = segment_fit(x, y)
    aics = {"power_law": aic(rss_lin, n, 3), "two_segment": aic(seg["rss"], n, 5)}
    best = min(aics.values())
    w = {k: math.exp(-(v-best)/2) for k, v in aics.items()}
    z = sum(w.values()); w = {k: v/z for k, v in w.items()}
    lines.append(f"\n### {label} (n={n})")
    lines.append(f"- power law: slope={lin.slope:+.4f} (p={lin.pvalue:.2e}), R2={lin.rvalue**2:.3f}, weight={w['power_law']:.3f}")
    lines.append(f"- two-segment: breakpoint log10Nc={seg['x0']:.2f} (n_low={int((x<seg['x0']).sum())} / n_high={int((x>=seg['x0']).sum())}), weight={w['two_segment']:.3f}")
    lines.append(f"  - LOW-Nc segment slope = {seg['b']:+.4f} (p={seg['p_b']:.3g})")
    lines.append(f"  - HIGH-Nc segment slope = {seg['b']+seg['g']:+.4f} (p={seg['p_bg']:.3g}) "
                 f"{'[FLAT — P1 supported]' if seg['p_bg']>0.05 else '[not flat]'}")
    return seg

def main():
    rows = load_primary_with_nc()
    lines = ["# P1 on the real census axis — pi vs log10(Nc)\n"]
    lines.append(f"Species with actual Nc in the primary set: {len(rows)}")

    x = np.array([math.log10(r["nc"]) for r in rows])
    y = np.array([math.log10(r["pi"]) for r in rows])
    seg = compare(x, y, "ALL classes pooled", lines)

    # plateau level vs floor band
    high = y[x >= seg["x0"]]
    plateau = float(10 ** np.median(high))
    floors = [2*mu/(u*d) for mu in MU_GRID for u in U_GRID for d in DELTA_GRID]
    lines.append(f"\nPlateau level (median pi on high-Nc segment) = {plateau:.5f}")
    lines.append(f"Floor band = [{min(floors):.4f}, {max(floors):.4f}]; central = {2*1e-8/(1e-5*0.18):.4f}")
    lines.append(f"P2 verdict: plateau {'INSIDE' if min(floors)<=plateau<=max(floors) else 'OUTSIDE'} the floor band")

    for cls in ("Aves", "Mammalia"):
        sub = [r for r in rows if r["cls"] == cls]
        if len(sub) >= 30:
            compare(np.array([math.log10(r["nc"]) for r in sub]),
                    np.array([math.log10(r["pi"]) for r in sub]),
                    f"within {cls}", lines)

    # proxy validation: our Nc vs Buffalo log10Nc for shared species
    lines.append("\n### proxy validation: our Nc vs Buffalo et al. (2021) log10Nc\n")
    buf = {}
    with open(CENSUS / "master_census_table.tsv") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d = dict(zip(h, f))
            if d["buffalo_log10Nc"] not in ("NA",""):
                buf[' '.join(d["scientific_name"].split()[:2]).lower()] = float(d["buffalo_log10Nc"])
    shared = [(r["nc"], buf[' '.join(r["species"].split()[:2]).lower()]) for r in rows
              if ' '.join(r["species"].split()[:2]).lower() in buf]
    if len(shared) >= 5:
        ours = np.log10([s[0] for s in shared]); theirs = np.array([s[1] for s in shared])
        rho, rp = stats.spearmanr(ours, theirs)
        lines.append(f"- shared species n={len(shared)}: Spearman rho(our log10Nc, Buffalo log10Nc) = {rho:.3f} (p={rp:.3g})")
        lines.append("- (these Buffalo values are for the same-species literature estimates, not our own derivations)")

    out = OUT / "p1_analysis_real_nc.md"
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
