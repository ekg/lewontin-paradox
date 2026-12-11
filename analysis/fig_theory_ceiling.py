#!/usr/bin/env python3
"""fig_theory: visualizing the formalism (2x2).

Panel A: pi_W/S vs Ne for a grid of u*delta (the crossover family): the
neutral slope-1 rise below the crossover Ne ~ 1/(4*u*delta), flattening to
the ceiling mu/(u*delta) above it. Uses the smooth form
H(Ne) = 4*Ne*mu / (1 + 4*Ne*u*delta) (genic s = 2*u*delta) with the correct limits.

Panel B: the class-mix prediction through the crossover: pi_ch = X*H(Ne)
saturating at X*mu/(u*delta) while pi_co = (1-X)*4*Ne*mu keeps scaling —
the single-site discriminating prediction the survey tests.

Panel C: where the measured band comes from: ceiling mu/(u*delta) as a
function of delta for the measured u range (Halldorsson 2016:
7.0e-6/bp/gen; Narasimhan 2017: 8.75e-6/bp/gen), with the observed
high-Nc pile median (0.0056) marked.

Panel D (operator-spec redo): repair acts on tracts — the same bias
changes which conserving allele rides. Two short haplotype pairs side by
side. Each pair: two haplotypes x two sites inside one conversion tract.
Site 1 carries a G/A mismatch (the W/S site); biased repair always
favors the G-bearing (top) haplotype's tract. Site 2 is the
GC-conserving neighbor: in the left pair the top haplotype carries C
(so C rides with the winning tract); in the right pair it carries G
(so G rides). Same repair bias, different conserving allele
transmitted — transmission at the neighboring site is coupled to the
biased resolution, not biased itself. (Lesecque 2013; Liu 2017.)
"""
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = __import__("pathlib").Path(__file__).resolve().parent.parent
OUT = REPO / "results/vgp500/v1/figs/fig_theory_ceiling.png"

mu = 1.0e-8          # per-site mutation rate (placeholder, cancels in shapes)
X = 0.6              # W/S-segregating fraction for the class-mix panel
u_meas = [7.0e-6, 8.75e-6]  # measured conversion coverage range

fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.5))

# ---- Panel A: the crossover family ----
ax = axes[0][0]
lne = [i/100 for i in range(100, 1500)]  # log10 Ne from 1 to 15
for ud in [1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5]:
    y = [math.log10(4*10**x*mu / (1 + 4*10**x*ud)) for x in lne]
    ax.plot(lne, y, lw=1.6, label=f"u\u03b4={ud:.0e}")
ax.plot(lne, [x + math.log10(4*mu) for x in lne], ls="--", color="#333333", lw=1.4,
        label="neutral: \u03c0 = 4N\u2091\u03bc")
ax.set_xlabel("log\u2081\u2080 N\u2091"); ax.set_ylabel("log\u2081\u2080 \u03c0 (W/S sites)")
ax.set_title("(A) the crossover family: \u03c0 \u2192 \u03bc/(u\u03b4) as N\u2091 passes 1/(4u\u03b4)")
ax.legend(fontsize=7, loc="lower right")

# ---- Panel B: the single-site class-mix prediction ----
ax = axes[0][1]
ud = 1e-7
y_ch = [math.log10(X*4*10**x*mu / (1 + 4*10**x*ud)) for x in lne]
y_co = [math.log10((1-X)*4*10**x*mu) for x in lne]
ax.plot(lne, y_ch, lw=2.0, color="#cc3311", label="\u03c0_ch (GC-changing): saturates at X\u00b7\u03bc/(u\u03b4)")
ax.plot(lne, y_co, lw=2.0, color="#4477aa", label="\u03c0_co (GC-conserving): keeps 4N\u2091\u03bc scaling")
ax.axvline(math.log10(1/(4*ud)), ls=":", color="grey", lw=1.2)
ax.text(math.log10(1/(4*ud))+0.1, ax.get_ylim()[0]+0.3, "crossover", fontsize=8, color="grey")
ax.set_xlabel("log\u2081\u2080 N\u2091"); ax.set_ylabel("log\u2081\u2080 \u03c0 per aligned column")
ax.set_title("(B) the single-site prediction: the strata decouple at the crossover")
ax.legend(fontsize=8, loc="lower right")

# ---- Panel C: the measured-parameter band ----
ax = axes[1][0]
deltas = [i/200 for i in range(5, 100)]
for u in u_meas:
    ceil = [mu/(u*d) for d in deltas]
    ax.plot([math.log10(d) for d in deltas], [math.log10(c) for c in ceil],
            lw=1.6, label=f"u = {u*1e6:.2f}e-6 (measured)")
ax.axhline(math.log10(0.0056), ls="--", color="#228833", lw=1.4,
           label="observed high-Nc pile median (0.0056)")
ax.set_xlabel("log\u2081\u2080 \u03b4 (per-conversion GC bias)"); ax.set_ylabel("log\u2081\u2080 ceiling \u03bc/(u\u03b4)")
ax.set_title("(C) the measured-parameter band: ceiling from measured u and \u03b4")
ax.legend(fontsize=8, loc="lower left")

# ---- Panel D (redo per operator spec): the same bias changes which ----
# ---- conserving allele rides ----
ax = axes[1][1]
ax.set_xlim(0, 12); ax.set_ylim(0, 10); ax.axis("off")

def pair(ax, x0, top, bot, rides_letter, rides_color):
    # two haplotypes x two sites, one tract; top = G-bearing (favored) haplotype
    yT, yB = 6.6, 4.6
    w, h = 1.05, 1.5
    ax.add_patch(plt.Rectangle((x0, yT), 2*w+0.9, h, facecolor="#f4f4f4",
                               edgecolor="#333333", lw=1.4))
    ax.add_patch(plt.Rectangle((x0, yB), 2*w+0.9, h, facecolor="#f4f4f4",
                               edgecolor="#333333", lw=1.4))
    # tract shading over site 1 and site 2
    ax.add_patch(plt.Rectangle((x0+0.15, yB-0.45), 2*w+0.6, (yT-yB)+h+0.9,
                               facecolor="#cfe3f2", edgecolor="#2b83ba",
                               lw=1.6, alpha=0.45))
    ax.text(x0+1.35, yB-0.85, "one conversion tract", fontsize=7.5,
            ha="center", color="#2b83ba")
    for i, (a, b) in enumerate(zip(top, bot)):
        xx = x0+0.5+i*1.15
        ax.text(xx, yT+h/2, a, fontsize=13, ha="center", va="center",
                color="#cc3311", fontweight="bold")
        ax.text(xx, yB+h/2, b, fontsize=13, ha="center", va="center",
                color="#cc3311", fontweight="bold")
    ax.text(x0-0.25, yT+h/2, "G-bearing", fontsize=8, va="center", ha="right")
    ax.text(x0-0.25, yB+h/2, "haplotype", fontsize=8, va="center", ha="right")
    # the biased resolution at site 1: G wins, top tract transmitted
    ax.annotate("", xy=(x0+0.5, yT+h+0.55), xytext=(x0+0.5, yT+h),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#008837"))
    ax.text(x0+0.5, yT+h+0.75, "G wins (biased repair)", fontsize=8,
            ha="center", color="#008837")
    # the conserving neighbor: its allele rides with the winning tract
    ax.annotate("", xy=(x0+1.65, yT+h+0.55), xytext=(x0+1.65, yT+h),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color=rides_color))
    ax.text(x0+1.65, yT+h+0.75, f"{rides_letter} rides with it",
            fontsize=8, ha="center", color=rides_color)
    ax.text(x0+0.5, yB-0.85+0.0, "", fontsize=1)

# left pair: conserving neighbor carries C on the G-bearing haplotype
pair(ax, 1.4, ("G", "C"), ("A", "G"), "C", "#7b3294")
# right pair: conserving neighbor carries G
pair(ax, 6.9, ("G", "G"), ("A", "C"), "G", "#7b3294")
ax.text(6.05, 8.75, "site 1: W/S   site 2: GC-conserving", fontsize=8,
        ha="center", color="#555555")
ax.text(6.05, 1.35,
        "same repair bias at the W/S site — different conserving allele rides\n"
        "(C at left, G at right): transmission at the neighboring site is\n"
        "coupled to the biased resolution, not biased itself  (Lesecque 2013; Liu 2017)",
        fontsize=8.5, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.45", fc="#fff8dc", ec="#b8860b", lw=0.9))
ax.set_title("(D) repair acts on tracts: the same bias changes which conserving allele rides")

fig.tight_layout()
fig.savefig(OUT, dpi=150)
print(f"wrote {OUT}")
