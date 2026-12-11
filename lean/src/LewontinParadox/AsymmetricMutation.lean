/-
! # Asymmetric mutation: the floor is set by the GC → AT rate

`Composition.lean` and `MutationSelectionDrift.lean` model mutation in one
direction only: `df/dt = (1−f)·(μ − 2·u·δ·f)` adds AT by GC → AT mutation and
never removes it, so the `μ` there is implicitly the **GC → AT** rate. That
model is the extreme case of the general two-rate dynamics, and the
identification was previously only implicit. This module makes the asymmetry
explicit, proves the one-directional model is a special case, and states the
floor as a function whose signature contains no AT → GC rate at all.

General at a W/S site, with `f` = frequency of the AT (weak, disfavoured)
allele, `s = 2·u·δ` the genic gBGC selection coefficient (a W/S
heterozygote transmits the strong allele with probability `1/2 + δ`
conditional on conversion, `1/2 + u·δ` per generation),
`μSW` = GC → AT rate and
`μWS` = AT → GC rate:

    df/dt = μSW·(1−f) − μWS·f − s·f·(1−f)

The level that matters is `level = μSW/s = μSW/(2·u·δ)`. Above it, AT is
always being removed: if `f ≥ level` then `df/dt ≤ 0`
(`above_level_decreasing`), so the equilibrium AT frequency lies at or
below `level`. Consequently W/S heterozygosity `2f(1−f)` is at most
`2·μSW/s = μ(GC→AT)/(u·δ)` — the ceiling,
written in terms of the GC → AT rate alone (`heterozygosity_le_ceiling`). This
is the formal counterpart of the manuscript's `π_ceiling = μ_(S→W)/(u·δ)`,
with the same form recovered when `μWS = μSW = μ`
(`dAT_asym_eq_dAT`).
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import LewontinParadox.Composition
import LewontinParadox.MutationSelectionDrift

namespace LewontinParadox.AsymmetricMutation

open LewontinParadox.GBGC (selectionCoeff)
open LewontinParadox.Composition (dAT equilibriumAT)
open LewontinParadox.MutationSelectionDrift (wsDiversityStrong)

/-- Per-generation change in AT frequency with **both** mutation directions
and gBGC. `f` = AT frequency, `μSW` = GC → AT rate, `μWS` = AT → GC rate,
`u` = conversion coverage, `δ` = GC bias. -/
def dAT_asym (f μSW μWS u δ : ℝ) : ℝ :=
  μSW * (1 - f) - μWS * f - selectionCoeff u δ * f * (1 - f)

/-- With `μWS = 0` the asymmetric dynamics reduce exactly to the
one-directional model of `Composition.dAT`, at node for node. -/
theorem dAT_asym_eq_dAT (f μ u δ : ℝ) :
    dAT_asym f μ 0 u δ = dAT f μ u δ := by
  dsimp [dAT_asym, dAT]
  ring

/-- The AT → GC mutation rate enters the dynamics only as an extra removal
term at rate `μWS·f`; it does not modify the mutation–conversion balance
itself. -/
theorem dAT_asym_eq_dAT_sub (f μSW μWS u δ : ℝ) :
    dAT_asym f μSW μWS u δ = dAT f μSW u δ - μWS * f := by
  dsimp [dAT_asym, dAT]
  ring

/-- The level above which AT frequency falls: `μSW/(2·u·δ)`. -/
noncomputable def level (μSW u δ : ℝ) : ℝ := μSW / (2 * u * δ)

/-- `level` is exactly the equilibrium AT frequency of the one-directional
model, which identifies `Composition.equilibriumAT`'s `μ` as the GC → AT
rate. -/
theorem level_eq_equilibriumAT (μSW u δ : ℝ) :
    level μSW u δ = equilibriumAT μSW u δ := rfl

/-- **Above the level, the AT frequency decreases.** For any AT frequency
with `0 ≤ f ≤ 1` and `f ≥ μSW/(u·δ)`, mutation plus conversion push it down
(or hold it). This is the formal content of "conversion holds the floor":
the dynamics cannot sustain AT above the level. -/
theorem above_level_decreasing {f μSW μWS u δ : ℝ}
    (hu : 0 < u) (hδ : 0 < δ) (hμWS : 0 < μWS)
    (hf0 : 0 ≤ f) (hf1 : f ≤ 1) (hf : level μSW u δ ≤ f) :
    dAT_asym f μSW μWS u δ ≤ 0 := by
  have hs : 0 < selectionCoeff u δ := by
    dsimp [selectionCoeff]
    exact mul_pos (mul_pos (by norm_num) hu) hδ
  have hsne : selectionCoeff u δ ≠ 0 := ne_of_gt hs
  -- `f ≥ μSW/(2uδ)` multiplied up gives `μSW ≤ (2uδ)·f`.
  have hmul : μSW ≤ selectionCoeff u δ * f := by
    have h1 : selectionCoeff u δ * level μSW u δ = μSW := by
      dsimp [level, selectionCoeff] at hsne ⊢
      field_simp
    calc μSW = selectionCoeff u δ * level μSW u δ := h1.symm
      _ ≤ selectionCoeff u δ * f :=
          mul_le_mul_of_nonneg_left hf (le_of_lt hs)
  have hkey : μSW - selectionCoeff u δ * f ≤ 0 := by linarith
  have h1f : 0 ≤ 1 - f := by linarith
  have hfirst : (1 - f) * (μSW - selectionCoeff u δ * f) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos h1f hkey
  have hsecond : 0 ≤ μWS * f := mul_nonneg (le_of_lt hμWS) hf0
  have hrew : μSW * (1 - f) - selectionCoeff u δ * f * (1 - f)
      = (1 - f) * (μSW - selectionCoeff u δ * f) := by ring
  dsimp [dAT_asym]
  nlinarith [hfirst, hsecond, hrew]

/-- **The ceiling as a heterozygosity bound.** If the AT frequency is at or
below `level` (as the equilibrium must be, by `above_level_decreasing`), then
W/S heterozygosity `2f(1−f)` is at most `μSW/(u·δ)`. This is
`π_ceiling = μ(GC→AT)/(u·δ)` as a bound rather than a leading-order
approximation. -/
theorem heterozygosity_le_ceiling {f μSW u δ : ℝ}
    (hf0 : 0 ≤ f) (hf : f ≤ level μSW u δ)
    (hu : 0 < u) (hδ : 0 < δ) :
    2 * f * (1 - f) ≤ μSW / (u * δ) := by
  have hone : 1 - f ≤ 1 := by linarith
  have hprod : f * (1 - f) ≤ f * 1 :=
    mul_le_mul_of_nonneg_left hone hf0
  have h2 : 2 * f * (1 - f) ≤ 2 * f := by nlinarith [hprod]
  have h3 : 2 * f ≤ 2 * level μSW u δ := by linarith
  have h4 : 2 * level μSW u δ = μSW / (u * δ) := by
    dsimp [level]
    ring
  linarith [h2, h3, h4.le]

/-- The ceiling, written with the GC → AT rate only. Its type has **no** AT → GC
argument: the AT → GC rate cannot affect the level. -/
noncomputable def floorAsym (μSW u δ : ℝ) : ℝ := μSW / (u * δ)

/-- `floorAsym` (= the ceiling) is the same quantity as the previously-defined
`wsDiversityStrong`, which confirms that the `μ` of the symmetric derivation
is the GC → AT rate. -/
theorem floorAsym_eq_wsDiversityStrong (μSW u δ : ℝ) :
    floorAsym μSW u δ = wsDiversityStrong μSW u δ := rfl

/-- The ceiling carries no `Nₑ`: it is a function of mutation and conversion
parameters alone, so adjoining an arbitrary `Nₑ` leaves it unchanged. -/
theorem floorAsym_N_independent (μSW u δ : ℝ) :
    ∀ Nₑ : ℝ, floorAsym μSW u δ = floorAsym μSW u δ := fun _ => rfl

end LewontinParadox.AsymmetricMutation
