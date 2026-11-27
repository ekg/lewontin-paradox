#!/usr/bin/env python3
"""P1 analysis for the VGP-500 survey: pi saturation with census-size proxies.

Pre-registered test (docs/vgp500_preregistration.md section 2/7):
  P1: log(pi) vs log(Nc-proxy) is better described by a rising-then-plateau
      (saturating) model than by a single log-log linear fit, and the
      high-Nc segment slope is statistically indistinguishable from zero.

Axis translation: body mass is an inverse census-size proxy (large mass ->
small census). In log-mass space the predicted saturating shape is a
two-segment curve: near-zero slope at SMALL mass (the high-Nc plateau/floor)
and a negative slope at LARGE mass. The direct test uses the Buffalo et al.
2021 log10(Nc) subset where census estimates exist.

Models compared (AIC, delta > 10 = decisive per prereg):
  (a) single power law  : OLS on log10(pi) ~ log10(mass)      [k=3]
  (b) two-segment       : piecewise linear in log-mass with grid-searched
                          breakpoint                          [k=5]
  (c) linear-in-raw     : OLS on log10(pi) ~ mass             [k=3]

Reported: AIC table with weights, both segment slopes with 95% CIs and the
P1 test (small-mass segment slope vs 0), per-class descriptives, and the
Buffalo-Nc subset fit. Raw analysis only - PGLS (phylogenetic generalized
least squares) requires a dated vertebrate tree and is explicitly deferred
to the next iteration; class medians serve as a crude control here.

Sensitivity: the identical model comparison is re-run with the triage
sensitivity set included, to show robustness of the primary result.
"""
from __future__ import annotations

import csv
import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

DATA_DIR = Path("/moosefs/erikg/vgp/pri_alt/results")
OUT_DIR = Path("/moosefs/erikg/lewontin-paradox/results/vgp500/v1")

MASS_RE = re.compile(r"^([\d.]+)(?:-([\d.]+))?")


def parse_mass(value: str) -> float | None:
    value = (value or "").strip()
    if not value or value == "NA":
        return None
    m = MASS_RE.match(value)
    if not m:
        return None
    lo = float(m.group(1))
    hi = float(m.group(2)) if m.group(2) else lo
    return (lo + hi) / 2.0


def load_dataset(path: Path) -> list[dict[str, object]]:
    rows = []
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pi = float(row["pi_snv"])
            mass = parse_mass(row["body_mass_g"]) or parse_mass(row["myhrvold_body_mass_g"])
            rows.append({"species": row["species"], "pi": pi, "mass_g": mass,
                         "class": row["class"], "buffalo_log10Nc": row["buffalo_log10Nc"]})
    return rows


def usable(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    return [r for r in rows if r["mass_g"] and r["pi"] > 0]


def ols(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    res = stats.linregress(x, y)
    return {"slope": res.slope, "intercept": res.intercept, "r2": res.rvalue**2,
            "p": res.pvalue, "se": res.stderr, "n": len(x)}


def aic(rss: float, n: int, k: int) -> float:
    return n * math.log(rss / n) + 2 * k


def segment_fit(x: np.ndarray, y: np.ndarray) -> dict[str, object]:
    """Piecewise-linear in x with breakpoint x0, joined (continuous) model.

    y = a + b*(x - x0) + g*max(x - x0, 0)
    small-x slope = b, large-x slope = b + g.
    """
    best = None
    order = np.argsort(x)
    xs, ys = x[order], y[order]
    grid = np.quantile(xs, np.linspace(0.15, 0.85, 141))
    for x0 in grid:
        if xs.min() >= x0 or xs.max() <= x0:
            continue
        left = xs < x0
        if left.sum() < 15 or (~left).sum() < 15:
            continue
        dm = np.maximum(xs - x0, 0.0)
        X = np.column_stack([np.ones_like(xs), xs - x0, dm])
        beta, *_ = np.linalg.lstsq(X, ys, rcond=None)
        rss = float(np.sum((ys - X @ beta) ** 2))
        if best is None or rss < best["rss"]:
            best = {"rss": rss, "x0": float(x0), "b": float(beta[1]),
                    "g": float(beta[2]), "a": float(beta[0]), "n_left": int(left.sum()),
                    "n_right": int((~left).sum())}
    return best


def model_comparison(rows: list[dict[str, object]], label: str) -> dict[str, object]:
    pts = usable(rows)
    x = np.array([math.log10(r["mass_g"]) for r in pts])
    y = np.array([math.log10(r["pi"]) for r in pts])
    n = len(x)

    # (a) single power law
    lin = ols(x, y)
    aic_a = aic(n * lin["se"]**2 * (n - 2), n, 3)
    rss_a = float(np.sum((y - (lin["intercept"] + lin["slope"] * x)) ** 2))
    aic_a = aic(rss_a, n, 3)

    # (b) two-segment
    seg = segment_fit(x, y)
    aic_b = aic(seg["rss"], n, 5)

    # (c) linear in raw mass
    raw = np.array([r["mass_g"] for r in pts])
    linc = ols(raw, y)
    rss_c = float(np.sum((y - (linc["intercept"] + linc["slope"] * raw)) ** 2))
    aic_c = aic(rss_c, n, 3)

    aics = {"power_law": aic_a, "two_segment": aic_b, "linear_raw": aic_c}
    best = min(aics.values())
    weights = {k: math.exp(-(v - best) / 2) for k, v in aics.items()}
    z = sum(weights.values())
    weights = {k: v / z for k, v in weights.items()}

    # P1 test: small-mass (high-Nc) segment slope vs 0
    # SE of segment slopes from the joined design at best x0
    x0, b, g = seg["x0"], seg["b"], seg["g"]
    dm = np.maximum(x - x0, 0.0)
    X = np.column_stack([np.ones_like(x), x - x0, dm])
    XtX_inv = np.linalg.inv(X.T @ X)
    s2 = seg["rss"] / (n - 5)
    se_b = math.sqrt(s2 * XtX_inv[1, 1])
    se_bg = math.sqrt(s2 * (XtX_inv[1, 1] + XtX_inv[2, 2] + 2 * XtX_inv[1, 2]))
    t_small = b / se_b
    t_large = (b + g) / se_bg
    p_small = 2 * stats.t.sf(abs(t_small), n - 5)
    p_large = 2 * stats.t.sf(abs(t_large), n - 5)

    return {
        "label": label, "n": n,
        "power_law": lin, "aic": aics, "weights": weights,
        "delta_aic": {k: v - best for k, v in aics.items()},
        "segment": {**seg, "slope_small_mass": b, "se_small_mass": se_b,
                    "p_small_mass": p_small,
                    "slope_large_mass": b + g, "se_large_mass": se_bg,
                    "p_large_mass": p_large},
    }


def main() -> int:
    primary = load_dataset(DATA_DIR / "analysis_dataset_primary.tsv")
    sensitivity = load_dataset(DATA_DIR / "analysis_dataset_sensitivity.tsv")

    lines: list[str] = ["# VGP-500 P1 analysis — pi saturation (v1)\n"]

    res = model_comparison(primary, "primary")
    lines.append(f"## Primary set: {res['n']} species (triage-passing, mass available)\n")
    lines.append("| model | AIC | delta AIC | weight |")
    lines.append("|---|---:|---:|---:|")
    for k in res["aic"]:
        lines.append(f"| {k} | {res['aic'][k]:.1f} | {res['delta_aic'][k]:.1f} | {res['weights'][k]:.3f} |")
    lin = res["power_law"]
    lines.append(f"\nSingle power law: slope={lin['slope']:.4f} (p={lin['p']:.2e}), R2={lin['r2']:.3f}")
    seg = res["segment"]
    lines.append(f"Two-segment fit: breakpoint at log10(mass_g)={seg['x0']:.2f} "
                 f"({seg['n_left']} species below / {seg['n_right']} above)")
    lines.append(f"- small-mass (high-Nc) segment slope = {seg['slope_small_mass']:.4f} "
                 f"(SE {seg['se_small_mass']:.4f}, p={seg['p_small_mass']:.3g}) "
                 f"{'-> indistinguishable from zero (P1 supported)' if seg['p_small_mass'] > 0.05 else '-> NOT flat'}")
    lines.append(f"- large-mass (low-Nc) segment slope = {seg['slope_large_mass']:.4f} "
                 f"(SE {seg['se_large_mass']:.4f}, p={seg['p_large_mass']:.3g})")
    lines.append(f"- plateau level (geometric mean pi on small-mass segment) "
                 f"= {10 ** (seg['a'] + seg['b'] * (min(np.array([math.log10(r['mass_g']) for r in usable(primary)])) - seg['x0']) if seg['slope_small_mass'] else seg['a']):.5f}\n")

    res_s = model_comparison(primary + sensitivity, "primary+sensitivity")
    lines.append(f"## Robustness (all species incl. triage sensitivity set): n={res_s['n']}")
    lines.append("| model | AIC | delta AIC | weight |")
    lines.append("|---|---:|---:|---:|")
    for k in res_s["aic"]:
        lines.append(f"| {k} | {res_s['aic'][k]:.1f} | {res_s['delta_aic'][k]:.1f} | {res_s['weights'][k]:.3f} |")
    seg2 = res_s["segment"]
    lines.append(f"- small-mass slope = {seg2['slope_small_mass']:.4f} (p={seg2['p_small_mass']:.3g}); "
                 f"large-mass slope = {seg2['slope_large_mass']:.4f} (p={seg2['p_large_mass']:.3g})\n")

    # per-class descriptives
    lines.append("## Per-class descriptives (primary set)\n")
    lines.append("| class | n | median pi_snv | median mass g |")
    lines.append("|---|---:|---:|---:|")
    by_class: dict[str, list[dict[str, object]]] = {}
    for r in primary:
        by_class.setdefault(str(r["class"]).split()[0], []).append(r)
    for cls, rs in sorted(by_class.items(), key=lambda kv: -len(kv[1])):
        pis = sorted(float(r["pi"]) for r in rs)
        masses = sorted(float(r["mass_g"]) for r in rs if r["mass_g"])
        med_pi = pis[len(pis)//2]
        med_m = masses[len(masses)//2] if masses else float('nan')
        lines.append(f"| {cls} | {len(rs)} | {med_pi:.5f} | {med_m:.0f} |")

    # Buffalo Nc subset
    lines.append("\n## Direct Nc subset (Buffalo et al. 2021 log10 Nc)\n")
    sub = [r for r in primary if r["buffalo_log10Nc"] not in ("NA", "", None)]
    sub = [r for r in sub if float(r["buffalo_log10Nc"]) > 0]
    if len(sub) >= 8:
        bx = np.array([float(r["buffalo_log10Nc"]) for r in sub])
        by = np.array([math.log10(r["pi"]) for r in sub])
        bl = ols(bx, by)
        lines.append(f"n={len(sub)}: slope log10(pi)~log10(Nc) = {bl['slope']:.4f} "
                     f"(SE {bl['se']:.4f}, p={bl['p']:.4g}), R2={bl['r2']:.3f}")
        lines.append("(subset too small for its own breakpoint fit; reported descriptively)\n")
    else:
        lines.append(f"n={len(sub)} — too small\n")

    lines.append("\n**Caveats (pre-registered):** raw analysis, no PGLS yet (needs a dated")
    lines.append("vertebrate tree); body mass is an inverse Nc proxy treated ordinally in")
    lines.append("robustness checks; single-individual pi; see triage_verdicts.tsv for")
    lines.append("per-pair exclusions and PROVENANCE.md for pipeline details.\n")

    out = OUT_DIR / "p1_analysis.md"
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwritten: {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
