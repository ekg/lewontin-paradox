# Lean 4 formalization

A small, machine-checked companion to `../review.md` and `../main.md`.
It depends on **Mathlib** (only for the real numbers and the `ring` /
`linarith` / `field_simp` / `positivity` tactics); the population-genetic
content is all ours.

## What is proven (no `sorry`, no axioms besides one clearly-labeled
imported hypothesis)

| Module | Statement (selected) | What it says |
|---|---|---|
| `Heterozygosity` | `het p = 2·p·(1−p)`, `het_nonneg`, `het_le_half`, `het_eq_zero_iff`, `theta Nₑ μ = 4·Nₑ·μ` | the elementary heterozygosity / θ facts |
| `ObservableFraction` | `obsFrac h L = 1 − (1−h)^L`, `obsFrac_le_Lh` (`≤ L·h`), `obsFrac_nonneg`, `obs_plus_silent` | the **correct** part of the document: silent-conversion *detection* probability (a measurement caveat, not a diversity force) |
| `Transmission` | `distortion4 (1/2) = 0`, `expectedDistortion_eq_zero_iff` (`= 0 ↔ bias = 1/2`), `gBGC_distortion2_eq_zero_iff` | **unbiased gene conversion has zero mean transmission distortion** — a martingale, not a homogenization drain; gBGC is the only directional bias |
| `DocumentModel` | `balance_roots`, `lossRate_positive` | the document's §5.2 derivation, reproduced *verbatim*: the algebra is correct |
| `Coalescent` | `E_pairwise_pi_eq` (`= 4·Nₑ·μ`), `E_pi_independent_of_c` | from the marginal-coalescent invariance (Wiuf & Hein 2000), `E[π]` is independent of `c` |
| `Refutation` | `doc_eq_coalescent_iff` (`μ/(c·L) = 4·Nₑ·μ ↔ c·L·Nₑ = 1/4`), `loss_term_contradicts_zero_pressure`, `master_refutation` | the document's equilibrium matches the neutral result only on a measure-zero relation; the asserted loss term contradicts the zero mean pressure |

**The one imported hypothesis** (`Coalescent.E_Tmrca_eq`): the Kingman-
coalescent mean pairwise time `E[T_MRCA] = 2Nₑ`. Proving it would require
formalizing the full coalescent process; the *consequences* (including
`c`-independence) are fully proven.

## Build

**One command, the same one CI runs:**

```bash
cd lean
./ci.sh                 # guards, then prebuilt Mathlib oleans, then lake build
./ci.sh --from-source    # skip the cache; compile Mathlib from source (~1-2 h)
```

`ci.sh` refuses to proceed if `src/` contains `sorry`, `admit`, or an `axiom`
declaration, then fetches the prebuilt Mathlib oleans matching the pinned
manifest and runs `lake build`. The default target is the `LewontinParadox`
library. `lake build` on its own does *not* fetch oleans — on a cold tree it
compiles all of Mathlib from source, which is the slow path; use `ci.sh` (or
`lake exe cache get` first) unless you want that.

CI: [`.github/workflows/lean.yml`](../.github/workflows/lean.yml) runs the same
guards and build on every push touching `lean/`, so the "it builds, no `sorry`,
no axioms" claim is enforced rather than asserted.

## Version pinning: exact reproducibility, dev tracking, tagged releases

A Lean/Mathlib project is pinned by **two committed files**, and both must stay
in version control:

| file | pins | current value |
|---|---|---|
| `lean-toolchain` | the Lean toolchain, resolved by `elan` | `leanprover/lean4:v4.32.0-rc1` |
| `lake-manifest.json` | the exact git **commit** of every dependency | `mathlib` at `08fd0d06ca41` |

`lakefile.toml` states *intent* (a branch, tag, or SHA per dependency);
`lake-manifest.json` records what that intent resolved to. Mathlib's build
cache is keyed to the resolved Mathlib commit, which is why pinning the manifest
and then calling `lake exe cache get` gives a fast, bit-for-bit reproducible
build rather than an hours-long source compile.

**Reproduce a historical build.** Check out the commit and run `./ci.sh`. Because
the manifest pins Mathlib by commit and the cache is keyed by that commit, you
get the same oleans the original build used. Nothing floats.

**Follow development.** `lake update` re-resolves every `inputRev` (here
`mathlib @ master`) to its current head, rewrites `lake-manifest.json`, and
bumps `lean-toolchain` if Mathlib requires a newer Lean. Review and commit both
files — the manifest diff *is* the upgrade. Because this moves Mathlib to
`master`, do it deliberately, and let CI confirm the build before merging.

**Pin to a tagged release or a historical distribution.** Change the requirement
to a tag or SHA and re-resolve, e.g. in `lakefile.toml`:

```toml
[[require]]
name = "mathlib"
scope = "leanprover-community"
version = "v4.32.0"      # or: rev = "08fd0d06ca41"
```

```bash
lake update mathlib && ./ci.sh
```

Prefer this over `master` for anything archival: a tag cannot be retargeted,
whereas `master` is whatever it is today. **Note on the current pin:**
`v4.32.0-rc1` is a release candidate, chosen because the locked Mathlib commit
requires it. RCs are superseded; before submission, re-pin to the corresponding
stable release (`v4.32.0` or later) with `lake update mathlib` and confirm CI is
green, so the archived artifact does not depend on an RC surviving on GitHub.

## Layout

```
src/LewontinParadox/
  Heterozygosity.lean     elementary H = 2p(1−p), θ = 4Nₑμ
  ObservableFraction.lean the legitimate "silent conversion" detection fact
  Transmission.lean       transmission-distortion model; the refutation of a
                          directional "homogenization pressure"
  DocumentModel.lean      main.md §5.2, formalized verbatim
  Coalescent.lean         marginal coalescent → E[π] = 4Nₑμ, c-independent
  Refutation.lean         assembles the master theorem
  LewontinParadox.lean    root import
```

Read the module docstrings (the `/-- ... -/` blocks) — they contain the
biological narrative and the citations (Wiuf & Hein 2000; Cole et al.
2012; Achaz & Schertzer 2023; Hermisson & Pfanner 2024).
