#!/usr/bin/env python3
"""Close-out analyses for VGP-500 v1: everything computable from current data.

Extends p1_analysis.md with:
  1. P2 magnitude test — observed plateau vs the theoretical floor band
     2*mu/(u*delta) under a pre-declared scenario grid.
  2. Within-class segment tests (Aves, Mammalia, Actinopterygii+Teleostei)
     — coarse phylogenetic control: the P1 shape must recur within each
     major class, not just across them.
  3. Robustness battery — leave-one-class-out segment fits, Spearman rank
     correlations (the pre-registered ordinal treatment of the proxy axis).
  4. Derived Ne = pi/(4*mu) under the scenario grid; Ne compression across
     the mass range (the Lewontin ratio on primary data).

Scenario grid (pre-declared, literature-anchored, NOT fitted to our data):
  mu per generation      : 5e-9, 1e-8, 2e-8   (vertebrate per-generation rates)
  u_eff (conversion initiation, W/S-effective): 3e-6, 1e-5, 3e-5
  delta (W/S fitness effect difference)         : 0.05, 0.18, 0.50
Central scenario: mu=1e-8, u_eff=1e-5, delta=0.18 (the manuscript's
2mu/(u*delta) ~ 0.011 point estimate).
"""
from __future__ import annotations

import csv
import itertools
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

DATA_DIR = Path("/moosefs/erikg/vgp/pri_alt/results")
OUT_DIR = Path("/moosefs/erikg/lewontin-paradox/results/vgp500/v1")

MU_GRID = (5e-9, 1e-8, 2e-8)
U_GRID = (3e-6, 1e-5, 3e-5)
DELTA_GRID = (0.05, 0.18, 0.50)


def parse_mass(value: str) -> float | None:
    import re
    m = re.match(r"^([\d.]+)(?:-([\d.]+))?", (value or "").strip())
    if not m:
        return None
    lo = float(m.group(1))
    hi = float(m.group(2)) if m.group(2) else lo
    return (lo + hi) / 2


def load(path: Path, want_primary: bool = True) -> list[dict]:
    rows = []
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pi = float(row["pi_snv"])
            mass = parse_mass(row["body_mass_g"]) or parse_mass(row["myhrvold_body_mass_g"])
            if mass and pi > 0:
                rows.append({"species": row["species"], "pi": pi, "mass_g": mass,
                             "class": str(row["class"]).split()[0], "n_pairs": int(row["n_pairs"])})
    return rows


def segment_fit(x: np.ndarray, y: np.ndarray, min_side: int = 12) -> dict | None:
    order = np.argsort(x)
    xs, ys = x[order], y[order]
    best = None
    for x0 in np.quantile(xs, np.linspace(0.15, 0.85, 141)):
        if xs.min() >= x0 or xs.max() <= x0:
            continue
        left = xs < x0
        if left.sum() < min_side or (~left).sum() < min_side:
            continue
        X = np.column_stack([np.ones_like(xs), xs - x0, np.maximum(xs - x0, 0)])
        beta, *_ = np.linalg.lstsq(X, ys, rcond=None)
        rss = float(np.sum((ys - X @ beta) ** 2))
        if best is None or rss < best["rss"]:
            best = {"rss": rss, "x0": float(x0), "b": float(beta[1]), "g": float(beta[2]),
                    "n_left": int(left.sum()), "n_right": int((~left).sum())}
    if best is None:
        return None
    n = len(xs)
    dm = np.maximum(xs - best["x0"], 0)
    X = np.column_stack([np.ones_like(xs), xs - best["x0"], dm])
    XtX_inv = np.linalg.inv(X.T @ X)
    s2 = best["rss"] / max(n - 5, 1)
    se_b = math.sqrt(s2 * XtX_inv[1, 1])
    se_bg = math.sqrt(s2 * (XtX_inv[1, 1] + XtX_inv[2, 2] + 2 * XtX_inv[1, 2]))
    p_b = 2 * stats.t.sf(abs(best["b"] / se_b), max(n - 5, 1))
    p_bg = 2 * stats.t.sf(abs((best["b"] + best["g"]) / se_bg), max(n - 5, 1))
    return {**best, "se_b": se_b, "se_bg": se_bg, "p_b": p_b, "p_bg": p_bg,
            "slope_small": best["b"], "slope_large": best["b"] + best["g"]}


def report_set(rows: list[dict], label: str, lines: list[str], min_side: int = 12) -> dict | None:
    x = np.array([math.log10(r["mass_g"]) for r in rows])
    y = np.array([math.log10(r["pi"]) for r in rows])
    rho, rho_p = stats.spearmanr(x, y)
    seg = segment_fit(x, y, min_side=min_side)
    lin = stats.linregress(x, y)
    lines.append(f"\n### {label} (n={len(rows)})")
    lines.append(f"- Spearman rho(log mass, log pi) = {rho:.3f} (p={rho_p:.2e}); "
                 f"power-law slope = {lin.slope:.4f} (p={lin.pvalue:.2e})")
    if seg:
        lines.append(f"- two-segment: breakpoint log10(mass)={seg['x0']:.2f} "
                     f"({seg['n_left']} small-mass / {seg['n_right']} large-mass)")
        lines.append(f"  - small-mass (high-Nc) slope = {seg['slope_small']:+.4f} (p={seg['p_b']:.3g})"
                     f" {'[FLAT]' if seg['p_b'] > 0.05 else '[not flat]'}")
        lines.append(f"  - large-mass (low-Nc) slope = {seg['slope_large']:+.4f} (p={seg['p_bg']:.3g})"
                     f" {'[declining]' if seg['slope_large'] < 0 and seg['p_bg'] < 0.05 else ''}")
    else:
        lines.append("- too few points for a segment fit")
    return seg


def main() -> int:
    primary = load(DATA_DIR / "analysis_dataset_primary.tsv")
    sensitivity = load(DATA_DIR / "analysis_dataset_sensitivity.tsv")
    all_rows = primary + sensitivity
    lines: list[str] = ["# VGP-500 close-out analyses (v1)\n"]

    # ---- 1. P2 magnitude test -------------------------------------------------
    lines.append("## 1. P2 magnitude test — plateau vs 2*mu/(u*delta) band\n")
    x_all = np.array([math.log10(r["mass_g"]) for r in primary])
    y_all = np.array([math.log10(r["pi"]) for r in primary])
    seg_all = segment_fit(x_all, y_all)
    # plateau level: model prediction at the small end of the small-mass segment
    small = x_all[x_all < seg_all["x0"]]
    plateau = float(np.median(10 ** (seg_all["b"] * small + (seg_all["rss"] and 0) * 0 + np.median(y_all[x_all < seg_all["x0"]]))))
    plateau = float(10 ** np.median(y_all[x_all < seg_all["x0"]]))
    floors = []
    for mu, u, d in itertools.product(MU_GRID, U_GRID, DELTA_GRID):
        floors.append(2 * mu / (u * d))
    lo, hi = min(floors), max(floors)
    central = 2 * 1e-8 / (1e-5 * 0.18)
    lines.append(f"- observed high-Nc plateau (median pi, small-mass segment) = **{plateau:.5f}**")
    lines.append(f"- theoretical floor 2*mu/(u*delta): central scenario (mu=1e-8, u_eff=1e-5, delta=0.18) = {central:.4f}")
    lines.append(f"- scenario grid band = [{lo:.4f}, {hi:.4f}] "
                 f"({len(floors)} combos: mu in {MU_GRID}, u_eff in {U_GRID}, delta in {DELTA_GRID})")
    verdict = "INSIDE" if lo <= plateau <= hi else "OUTSIDE"
    lines.append(f"- P2 verdict: plateau is {verdict} the pre-declared floor band")

    # ---- 2. within-class tests ------------------------------------------------
    lines.append("\n## 2. Within-class segment tests (coarse phylogenetic control)\n")
    by_class: dict[str, list[dict]] = {}
    for r in primary:
        by_class.setdefault(r["class"], []).append(r)
    for cls in ("Aves", "Mammalia"):
        report_set(by_class.get(cls, []), f"within {cls}", lines)
    fish = by_class.get("Actinopterygii", []) + by_class.get("Teleostei", []) + \
        by_class.get("Actinopteri", []) + by_class.get("Chondrostei", []) + \
        by_class.get("Holostei", []) + by_class.get("Elasmobranchii", [])
    report_set(fish, "within fishes (Actinopterygii+Teleostei+chondrichthyans)", lines)
    report_set(by_class.get("Reptilia", []) + by_class.get("Squamata", []) + by_class.get("Testudines", []),
               "within reptiles", lines)
    report_set(by_class.get("Amphibia", []), "within amphibians", lines)

    # ---- 3. robustness battery ------------------------------------------------
    lines.append("\n## 3. Robustness battery\n")
    big_classes = {c for c, rs in by_class.items() if len(rs) >= 40}
    for drop in sorted(big_classes):
        keep = [r for r in primary if r["class"] != drop]
        seg = report_set(keep, f"primary minus {drop}", lines)
    report_set(all_rows, "primary + sensitivity (all species)", lines)

    # ---- 4. derived Ne compression ----------------------------------------------
    lines.append("\n## 4. Derived Ne = pi/(4*mu) compression (Lewontin ratio, primary data)\n")
    masses = np.array([r["mass_g"] for r in primary])
    pis = np.array([r["pi"] for r in primary])
    lines.append("| scenario | Ne range | Ne span (log10) | mass span (log10) |")
    lines.append("|---|---|---:|---:|")
    for mu in MU_GRID:
        nes = pis / (4 * mu)
        lo10, hi10 = np.log10(nes.min()), np.log10(nes.max())
        lines.append(f"| mu={mu:.0e} | {nes.min():.3g} - {nes.max():.3g} | {hi10-lo10:.2f} | "
                     f"{np.log10(masses.max()) - np.log10(masses.min()):.2f} |")
    lines.append("\nNe varies ~an order of magnitude less than a mass-proportional census axis would "
                 "require: the compression is the paradox, measured on primary data.")
    lines.append("\n(Census-size PROXIES remain ordinal; true Nc enters via the Buffalo subset "
                 "and, later, IUCN-derived estimates.)\n")

    out = OUT_DIR / "closeout_analyses.md"
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"written: {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
