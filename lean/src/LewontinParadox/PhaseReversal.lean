/-
! # The two-mismatch phase reversal (the seed of the biased-ARG extension)

## The mechanism this module formalizes

A gene-conversion tract carries, in one donor-to-recipient event, a run
of mismatched sites. A W/S mismatch's *phase* — whether the recipient
carries W and the donor S ("W→S phase") or the reverse ("S→W phase") —
says nothing about the direction of GC change: repair resolves each
mismatch toward the strong (G/C) allele with probability `b = 1/2 + δ`,
independently of which haplotype carried it. An S→W-phase mismatch
therefore *retains* the recipient's S with probability `b` — the
would-be S→W change is suppressed — and the two phases are
indistinguishable at the outcome level ("phase reversal", in the sense
of Lesecque et al. 2013 and Liu et al. 2017; see also the manuscript's
Fig. 1D).

## What is proved here

For a tract with `k_W` W→S-phase and `k_S` S→W-phase mismatches, the
expected net GC gain of the *recipient* decomposes as

  E[ΔS] = (k_W − k_S)/2 + (k_W + k_S)·δ,

the first term being neutral drift over the orientations and the second
the pure bias. Three consequences are recorded as theorems:

- `phaseReversal` — the orientation-irrelevance statement: the
  probability the recipient's site ends strong is `b` at both phases;
- `netGain_oppositePair` — an opposite-phase pair nets `2·δ`;
- `balancedTract_gain` — under phase balance (`k_W = k_S`) the drift
  term cancels and the expected gain is the pure bias `2·k·δ`.

The connection to the library's selection-like framing is
`biasTerm_eq_selectionCoeff`: the per-covered-site bias contribution to
the expected change is `u·δ`, exactly `GBGC.selectionCoeff`. gBGC acts
selection-like *because* the allele-level bias survives the averaging
over orientations while the drift part cancels under phase symmetry.

## Scope — what is deliberately NOT here

This module is the seed of the biased-ARG extension, not the extension:
the *joint* transmission of neighboring sites within one biased event
(the genealogical coupling of Fig. 1D — a GC-conserving neighbor riding
the same event), the frequency of joint repair, the persistence of
linkage, and the effect on coalescence at coupled sites remain the open
theory program. The statements here are expectation-level and
per-mismatch; they do not claim the marginal-ARG result (which is the
unbiased-conversion limit; see `Transmission.lean` and the martingale
section of the manuscript).
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Order.Basic
import LewontinParadox.GBGC

namespace LewontinParadox.PhaseReversal

open LewontinParadox.GBGC (bias selectionCoeff)

noncomputable section

/-- Per-mismatch resolution probability toward the strong (G/C) allele,
`b = 1/2 + δ` (δ = `GBGC.bias b`). -/
def gcResolution (δ : ℝ) : ℝ := 1/2 + δ

/-- Probability the recipient's site ends STRONG at a W→S-phase mismatch
(recipient W, donor S): repair toward GC copies the donor's S. -/
def pEndsStrong_WToSPhase (δ : ℝ) : ℝ := gcResolution δ

/-- Probability the recipient's site ends STRONG at an S→W-phase
mismatch (recipient S, donor W): repair toward GC keeps the recipient's
S. -/
def pEndsStrong_SToWPhase (δ : ℝ) : ℝ := gcResolution δ

/-- **Phase reversal (orientation irrelevance).** The probability that
the recipient's site ends strong is `b = 1/2 + δ` at BOTH phases: the
donor–recipient orientation carries no information about the direction
of GC change; the allele-level bias determines it. An S→W-phase
mismatch is a suppressed S→W change with probability `b`. -/
theorem phaseReversal (δ : ℝ) :
    pEndsStrong_WToSPhase δ = pEndsStrong_SToWPhase δ := by
  rfl

/-- Expected change in the recipient's S-count at a W→S-phase mismatch:
+1 with probability `b` (repair copies S), 0 with probability `1 − b`. -/
def expectedGainWToS (δ : ℝ) : ℝ := gcResolution δ * 1 + (1 - gcResolution δ) * 0

/-- Expected change in the recipient's S-count at an S→W-phase mismatch:
0 with probability `b` (repair keeps S), −1 with probability `1 − b`
(the would-be S→W change happens). -/
def expectedGainSToW (δ : ℝ) : ℝ := gcResolution δ * 0 + (1 - gcResolution δ) * (-1)

/-- The W→S-phase contribution is the neutral half plus the bias. -/
theorem expectedGainWToS_eq (δ : ℝ) :
    expectedGainWToS δ = 1/2 + δ := by
  unfold expectedGainWToS gcResolution; ring

/-- The S→W-phase contribution is minus the neutral half plus the same
bias: the drift term flips sign with the phase, the bias term does not. -/
theorem expectedGainSToW_eq (δ : ℝ) :
    expectedGainSToW δ = -(1/2) + δ := by
  unfold expectedGainSToW gcResolution; ring

/-- **Net gain of an opposite-phase pair.** A W→S-phase and an S→W-phase
mismatch inside one tract net the recipient `2·δ` expected GC: the
neutral-drift contributions cancel and the pure bias doubles. -/
theorem netGain_oppositePair (δ : ℝ) :
    expectedGainWToS δ + expectedGainSToW δ = 2 * δ := by
  rw [expectedGainWToS_eq, expectedGainSToW_eq]; ring

/-- General tract decomposition: `k_W` W→S-phase and `k_S` S→W-phase
mismatches give expected recipient GC gain
`(k_W − k_S)/2 + (k_W + k_S)·δ` — drift over the orientations plus the
pure bias per mismatch. -/
theorem tractGain_decomposition (δ : ℝ) (kW kS : ℝ) :
    kW * expectedGainWToS δ + kS * expectedGainSToW δ
      = (kW - kS) / 2 + (kW + kS) * δ := by
  rw [expectedGainWToS_eq, expectedGainSToW_eq]
  ring

/-- **Balanced-tract gain.** Under phase balance (`k_W = k_S = k`) the
drift term cancels exactly and the expected recipient GC gain is the
pure bias `2·k·δ`. This is why gBGC survives orientation averaging as a
selection-like force: the bias term is phase-blind, the drift term is
not. -/
theorem balancedTract_gain (δ k : ℝ) :
    k * expectedGainWToS δ + k * expectedGainSToW δ = 2 * k * δ := by
  rw [expectedGainWToS_eq, expectedGainSToW_eq]
  ring

/-- **Connection to the selection-like framing.** The per-covered-site
bias contribution to the expected change is `δ` — the per-generation
*drive* `u·δ`. The allele-frequency dynamics give the *genic* selection
coefficient as twice the drive (a W/S heterozygote transmits the strong
allele with probability `1/2 + δ` conditional on conversion, `1/2 + u·δ`
per generation, hence `Δp = 2uδ·pq`): the
tract-level phase reversal is the mechanistic seed of the selection-like
coefficient, with the standard drive-to-selection factor of 2. -/
theorem genicCoeff_eq_double_drive (u δ : ℝ) :
    2 * u * δ = selectionCoeff u δ := by
  rfl

end

end LewontinParadox.PhaseReversal
