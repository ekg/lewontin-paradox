#!/usr/bin/env python3
"""fig_theory: visualizing the formalism.

Panel A: pi_W/S vs Ne for a grid of u*delta (the crossover family): the
neutral slope-1 rise below the crossover Ne ~ 1/(2*u*delta), flattening to
the ceiling 2*mu/(u*delta) above it. Uses the smooth form
H(Ne) = 4*Ne*mu / (1 + 2*Ne*u*delta) with the correct limits.

Panel B: the class-mix prediction through the crossover: pi_ch = X*H(Ne)
saturating at X*2*mu/(u*delta) while pi_co = (1-X)*4*Ne*mu keeps scaling —
the discriminating prediction the survey tests.

Panel C: where the measured band comes from: ceiling 2*mu/(u*delta) as a
function of delta for the measured u range (Halldorsson 2016:
7.0e-6/bp/gen; Narasimhan 2017: 8.75e-6/bp/gen), with the observed
high-Nc pile median (0.0056) marked.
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

fig, axes = plt.subplots(1, 3, figsize=(16, 5.0))

# ---- Panel A: the crossover family ----
ax = axes[0]
lne = [i/100 for i in range(100, 1500)]  # log10 Ne from 1 to 15
for ud in [1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5]:
    y = [math.log10(4*10**x*mu / (1 + 2*10**x*ud)) for x in lne]
    ax.plot(lne, y, lw=1.6, label=f"u\u03b4={ud:.0e}")
# neutral expectation
ax.plot(lne, [x + math.log10(4*mu) for x in lne], ls="--", color="#333333", lw=1.4,
        label="neutral: \u03c0 = 4N\u2091\u03bc")
ax.set_xlabel("log\u2081\u2080 N\u2091"); ax.set_ylabel("log\u2081\u2080 \u03c0 (W/S sites)")
ax.set_title("(A) the crossover family: \u03c0 \u2192 2\u03bc/(u\u03b4) as N\u2091 passes 1/(2u\u03b4)")
ax.legend(fontsize=7, loc="lower right")

# ---- Panel B: the discriminating prediction (class mix) ----
ax = axes[1]
ud = 1e-7  # one parameter set
y_ch = [math.log10(X*4*10**x*mu / (1 + 2*10**x*ud)) for x in lne]
y_co = [math.log10((1-X)*4*10**x*mu) for x in lne]
ax.plot(lne, y_ch, lw=2.0, color="#cc3311", label="\u03c0_ch (GC-changing): saturates at X\u00b72\u03bc/(u\u03b4)")
ax.plot(lne, y_co, lw=2.0, color="#4477aa", label="\u03c0_co (GC-conserving): keeps 4N\u2091\u03bc scaling")
ax.axvline(math.log10(1/(2*ud)), ls=":", color="grey", lw=1.2)
ax.text(math.log10(1/(2*ud))+0.1, ax.get_ylim()[0]+0.3, "crossover", fontsize=8, color="grey")
ax.set_xlabel("log\u2081\u2080 N\u2091"); ax.set_ylabel("log\u2081\u2080 \u03c0 per aligned column")
ax.set_title("(B) the discriminating prediction: the strata decouple at the crossover")
ax.legend(fontsize=8, loc="lower right")

# ---- Panel C: how the measured band arises ----
ax = axes[2]
deltas = [i/200 for i in range(5, 100)]  # 0.025 .. 0.5
for u in u_meas:
    ceil = [2*mu/(u*d) for d in deltas]
    ax.plot([math.log10(d) for d in deltas], [math.log10(c) for c in ceil],
            lw=1.6, label=f"u = {u*1e6:.2f}e-6 (measured)")
ax.axhline(math.log10(0.0056), ls="--", color="#228833", lw=1.4,
           label="observed high-Nc pile median (0.0056)")
ax.set_xlabel("log\u2081\u2080 \u03b4 (per-conversion GC bias)"); ax.set_ylabel("log\u2081\u2080 ceiling 2\u03bc/(u\u03b4)")
ax.set_title("(C) the measured-parameter band: ceiling from measured u and \u03b4")
ax.legend(fontsize=8, loc="lower left")

fig.tight_layout()
fig.savefig(OUT, dpi=150)
print(f"wrote {OUT}")
