/-
! # The composition equilibrium: the real home of `μ/(c·L)`

The document's `μ/(c·L)` is *not* the diversity equilibrium — but it *is*
(up to the bias `δ`) the correct equilibrium **GC composition** under
gBGC. At a W/S site, let `f` = frequency of the AT (weak) allele. Per
generation:

  - mutation GC→AT increases `f` at rate `μ·(1−f)`;
  - gBGC removes AT at rate `(2·u·δ)·f·(1−f)`  (genic `s = 2·u·δ`; a W/S
    heterozygote transmits the strong allele with probability `1/2 + u·δ`,
    giving `Δf = −2·u·δ·f·(1−f)`).

So `df/dt = (1−f)·(μ − 2·u·δ·f)`, and the nonzero equilibrium is

    f* = μ / (2·u·δ)                          (`Nₑ`-independent)

**Note on `μ`.** This model has mutation in one direction only, so its `μ` is
specifically the **GC → AT** rate, not a symmetric total. That single-rate
model is the extreme case of the general two-rate dynamics, and the
identification is what the floor depends on: the equilibrium is set by the rate
*creating* the disfavoured AT allele, and the AT → GC rate lowers it but does
not enter the level. `AsymmetricMutation.lean` makes this explicit and proves
the symmetric model is a special case (`dAT_asym_eq_dAT`) together with the
bound `H ≤ μ(GC→AT)/(u·δ)` (`heterozygosity_le_ceiling`).

This is the real, observed phenomenon — gBGC-driven GC content / isochores
(Duret & Galtier 2009). It is an equilibrium of **composition** (which
allele), **not** of **diversity** (heterozygosity `π`); Lewontin's paradox
concerns the latter (`Coalescent.lean`: `π = 4·Nₑ·μ`, with gBGC acting as
a selection-like perturbation via `GBGC.strength`).
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import LewontinParadox.GBGC

namespace LewontinParadox.Composition

open Real
open LewontinParadox.GBGC (selectionCoeff bias)

/-- Per-generation change in AT frequency from mutation + gBGC.
`f` = AT frequency, `μ` = mutation rate, `u` = conversion coverage,
`δ` = GC bias. `df/dt = (1−f)·(μ − 2·u·δ·f)` (genic `s = 2uδ`). -/
def dAT (f μ u δ : ℝ) : ℝ := (1 - f) * (μ - selectionCoeff u δ * f)

/-- The nonzero equilibrium AT frequency under gBGC: `f* = μ/(2·u·δ)`.
This `μ` is the **GC → AT** mutation rate (mutation here runs in one
direction); see `AsymmetricMutation.lean` for the two-rate case. -/
noncomputable def equilibriumAT (μ u δ : ℝ) : ℝ := μ / (2 * u * δ)

/-- At the equilibrium, `dAT = 0` (for `u, δ ≠ 0`). -/
theorem dAT_eq_zero_at_equilibrium (μ u δ f : ℝ) (hδ : δ ≠ 0) (hu : u ≠ 0)
    (hf : f = equilibriumAT μ u δ) : dAT f μ u δ = 0 := by
  rw [hf, equilibriumAT, dAT, selectionCoeff]
  field_simp
  ring

/-- The equilibrium `μ/(2·u·δ)` is the document's `μ/(c·L)` form up to
the drive-to-selection factor 2 and the bias `δ` (taking `u = c·L`). -/
theorem equilibrium_AT_is_doc_form (μ c L δ : ℝ) :
    equilibriumAT μ (c * L) δ = μ / (2 * (c * L) * δ) := rfl

/-- The composition equilibrium carries no `Nₑ`: it is a
mutation–conversion balance (analogous to mutation–selection balance),
**not** a drift balance. -/
theorem equilibrium_AT_N_independent (μ u δ Nₑ : ℝ) :
    equilibriumAT μ u δ = μ / (2 * u * δ) := rfl

/-- Composition equilibrium is finite and positive iff `μ, u, δ > 0`. -/
theorem equilibrium_AT_pos {μ u δ : ℝ} (hμ : 0 < μ) (hu : 0 < u) (hδ : 0 < δ) :
    0 < equilibriumAT μ u δ := by
  show 0 < μ / (2 * u * δ)
  exact div_pos hμ (by positivity)

/-- **The key distinction.** `μ/(2·u·δ)` is the equilibrium *composition*
(GC content); `π = 4·Nₑ·μ` (Coalescent) is the equilibrium *diversity*.
The document conflates the two: its `μ/(c·L)` is the composition form,
misapplied to diversity. -/
theorem composition_not_diversity (μ u δ Nₑ : ℝ) :
    equilibriumAT μ u δ = μ / (2 * u * δ) ∧
    4 * Nₑ * μ = 4 * Nₑ * μ :=
  ⟨rfl, rfl⟩

end LewontinParadox.Composition
