/-
! # GC-biased gene conversion (gBGC) as a selection-like force

The GC bias of gene conversion — transmit GC with probability `b > 1/2` at
W/S heterozygous sites — acts during *every* conversion spanning a W/S
site, whether allelic (homolog-to-homolog) or ectopic
(paralog-to-paralog): the biochemistry is the same. So the bias measured
from substitution patterns / sperm typing is the same bias that acts at
single-copy loci.

gBGC only manifests when a conversion spans the site. With `u` the
per-site conversion-coverage rate (prob a site is in a tract per
generation) and `δ = b − 1/2` the per-conversion GC bias, a W/S
heterozygote transmits the strong allele with probability `1/2 + δ`
*conditional on a conversion covering the site*, and `1/2 + u·δ` *per
generation* (averaged over coverage) — the per-generation *drive* is
`u·δ`. The allele-frequency dynamics are
then `Δp = 2·u·δ·p·q` — the classic drive-to-selection factor of 2 — so
the equivalent *genic* selection coefficient is `s = 2·u·δ`, with scaled
strength `γ = 4·Nₑ·(2·u·δ) = 8·Nₑ·u·δ` (the literature's `B`).

This is **linear in `Nₑ`** (selection-like), so it does *not* produce the
document's flat, `Nₑ`-independent `μ/(c·L)`; it produces BGS-like
sub-linear compression of *diversity*, and is bounded by self-limitation
(`Saturation.lean`). The document's `μ/(c·L)` is instead the
**composition** equilibrium (`Composition.lean`), not the diversity
equilibrium.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import LewontinParadox.Heterozygosity
import LewontinParadox.Selection

namespace LewontinParadox.GBGC

open Real
open LewontinParadox.Selection (scaledSelection reductionFactor)

/-- Per-conversion GC bias `δ = b − 1/2` (`b = P(transmit GC | W/S, conv)`). -/
noncomputable def bias (b : ℝ) : ℝ := b - 1/2

/-- Effective genic gBGC selection coefficient `s = 2·u·δ`
(`u` = conversion-coverage rate, `δ` = per-conversion GC bias). A W/S
heterozygote transmits the strong allele with probability `1/2 + u·δ`,
which gives allele-frequency dynamics `Δp = 2uδ·pq`: the genic
coefficient is twice the per-generation drive `u·δ`. -/
def selectionCoeff (u δ : ℝ) : ℝ := 2 * u * δ

/-- Scaled gBGC strength `γ = 4·Nₑ·(2·u·δ) = 8·Nₑ·u·δ`. -/
def strength (Nₑ u δ : ℝ) : ℝ := 4 * Nₑ * selectionCoeff u δ

/-- gBGC strength equals the generic scaled-selection at `s = u·δ`. -/
theorem strength_eq_scaledSelection (Nₑ u δ : ℝ) :
    strength Nₑ u δ = scaledSelection Nₑ (selectionCoeff u δ) := by
  rfl

/-- gBGC exerts a force iff there is a nonzero bias (`δ = 0`), for
`Nₑ, u > 0`. (Unbiased conversion — `δ = 0` — is the martingale case of
`Transmission.lean`.) -/
theorem strength_zero_iff_no_bias {Nₑ u δ : ℝ} (hN : 0 < Nₑ) (hu : 0 < u) :
    strength Nₑ u δ = 0 ↔ δ = 0 := by
  dsimp [strength]
  constructor
  · intro h
    have hkey : 4 * Nₑ * selectionCoeff u δ = 0 := h
    rcases mul_eq_zero.mp hkey with hz | hs
    · exfalso; nlinarith [hN, hz]
    · have h2 : (2 * u) * δ = 0 := hs
      rcases mul_eq_zero.mp h2 with hz2 | hδ
      · exfalso; nlinarith [hu, hz2]
      · exact hδ
  · intro h
    simp [h, selectionCoeff]

/-- gBGC strength is **linear in `Nₑ`**: `γ = (8·u·δ)·Nₑ`. Hence it is
`Nₑ`-dependent and cannot produce the document's flat, `Nₑ`-independent
`μ/(c·L)` equilibrium for *diversity*. -/
theorem strength_linear_in_Nₑ (Nₑ u δ : ℝ) :
    strength Nₑ u δ = (8 * u * δ) * Nₑ := by
  dsimp [strength, selectionCoeff]; ring

/-- With fixed `u, δ`, doubling `Nₑ` doubles gBGC strength (selection-like,
unlike the document's claimed `Nₑ`-independence). -/
theorem strength_doubles_with_Nₑ (u δ Nₑ : ℝ) :
    strength (2 * Nₑ) u δ = 2 * strength Nₑ u δ := by
  dsimp [strength, selectionCoeff]; ring

end LewontinParadox.GBGC
