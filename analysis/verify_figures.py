#!/usr/bin/env python3
"""C10 visual-inspection gate: programmatic verification that every figure
in results/vgp500/v1/figs/ actually contains plotted data.

Motivation: the empty fig16 shipped 3-4 times before being caught; eyeball
inspection does not scale and (for agents) image reads are capped. This
gate is run before any figure commit:

  1. ink fraction: non-white pixel share (fail < 2%: axes/labels only)
  2. clade-color presence: the spectral palette is drawn with alpha, so
     points appear as alpha-blended composites over white; each expected
     clade color must appear within tolerance of its blend.
  3. per-figure expected clades: figures known to color by clade declare
     which clades must be present; others are skipped for color checks.

Usage: python3 analysis/verify_figures.py [--figs DIR] [--strict]
Exit: 0 all pass; 1 any fail (with per-figure report on stdout).
"""
import sys
from pathlib import Path
from collections import Counter
from PIL import Image

REPO = Path(__file__).resolve().parent.parent
FIGS = REPO / "results/vgp500/v1/figs"

# spectral palette (must match the CLASS_COLORS in the generators)
PALETTE = {"Fishes": (43, 131, 186), "Mammalia": (215, 25, 28),
           "Aves": (253, 174, 97), "Reptilia": (123, 50, 148),
           "Amphibia": (0, 136, 55), "Other": (153, 153, 153)}
# figures that color points by clade -> clades that MUST be present
BY_CLADE = {
    "fig01_money_plot.png": ["Mammalia", "Aves", "Fishes"],
    "fig06_two_speed_genome.png": ["Mammalia", "Aves", "Fishes"],
    "fig13_pi_vs_real_nc.png": ["Mammalia", "Aves", "Fishes"],
    "fig15_ne_vs_nc.png": ["Mammalia", "Aves", "Fishes"],
    "fig17_anchor_panel.png": ["Mammalia", "Aves", "Fishes"],
    "fig20_ne_vs_gbgc.png": ["Mammalia", "Aves", "Fishes"],
}
ALPHAS = (0.55, 0.6, 0.65, 0.7)   # common alpha values in the generators

def blend(c, a):
    return tuple(round(v * a + 255 * (1 - a)) for v in c)

def check(path, strict):
    im = Image.open(path).convert("RGB")
    cnt = Counter(im.getdata())
    w, h = im.size
    total = w * h
    ink = sum(v for k, v in cnt.items() if k != (255, 255, 255)) / total
    report = [f"{path.name}: {w}x{h} ink {100*ink:.2f}%"]
    ok = ink >= 0.02
    if not ok:
        report.append("  FAIL: near-empty (axes/labels only)")
    for clade in BY_CLADE.get(path.name, []):
        c = PALETTE[clade]
        found = any(sum(v for k, v in cnt.items()
                        if abs(k[0]-b[0]) < 14 and abs(k[1]-b[1]) < 14
                        and abs(k[2]-b[2]) < 14) > 40
                    for a in ALPHAS for b in [blend(c, a)])
        if not found:
            # tolerate: clade may be absent from this figure's data
            report.append(f"  warn: no {clade}-colored points detected")
            if strict:
                ok = False
    return ok, report

def main():
    args = sys.argv[1:]
    strict = "--strict" in args
    figs = FIGS
    for i, a in enumerate(args):
        if a == "--figs":
            figs = Path(args[i + 1])
    all_ok = True
    for p in sorted(figs.glob("*.png")):
        ok, rep = check(p, strict)
        print("\n".join(rep))
        all_ok &= ok
    print("\nGATE:", "PASS" if all_ok else "FAIL")
    sys.exit(0 if all_ok else 1)

if __name__ == "__main__":
    main()
