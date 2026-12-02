# Polarized substitution spectra: gBGC intensity vs census size

## Why this analysis exists

The site-class composition test (`variant_classes/RESULTS.md`) was a null on the
census-size axis, and it could not have been otherwise: within a single
individual an A/G difference carries **no direction**. AT→GC and GC→AT look
identical. gBGC pushes the first and resists the second, so without an ancestor
the mechanism is invisible.

Polarization supplies the ancestor. If the outgroup sequence at a site is A and
the study species has G, that change is AT→GC. The asymmetry between GC-increasing
and GC-decreasing substitutions is then a **direct** gBGC intensity reading, with:

- a clean null of **0** (equal flux both ways)
- **immunity to linked selection** (blind to GC class, cancels)
- **immunity to transition bias** (we use all substitutions, polarized)
- CpG sites removed (deamination is C→T, i.e. GC-decreasing, and would read as
  anti-gBGC)

Statistic: `asym = (up − down) / (up + down)`, CpG-excluded.

## Data and pipeline (one flow, `analysis/run_divergence.sh`)

VGP already computed a FastGA all-vs-all over the Phase 1 set (paper: "336,980
pairwise alignment files in PAF format per method"), so no new alignments were run.

1. **Outgroups** (`select_outgroups.R`): nearest relative per species from the
   official ROADIES v1.1.16b tree, restricted to assemblies both present in the
   all-vs-all set and available locally. Top-3 candidates ranked, because FastGA
   sometimes emits an empty PAF and the driver must fall back.
2. **Fetch** the existing cross-species PAF (flat staging dir preferred; the
   per-accession dirs hold each pair once and cover only ~half the accessions).
3. **Exact-1:1 enforce** with `enforce_exact_paf_multiplicity` — the identical
   function that produced the validated pri/alt sets.
4. **Count directionally** (`vc_count`) with the outgroup as target.
   Pairs are stored in only one direction, so the driver detects the query
   accession from the PAF and inverts when needed.

**Validation:** the same PAF read in both orientations gives exactly mirrored
asymmetry (+0.02928930 / −0.02928930).

## Coverage

| | |
|---|---|
| outgroups assigned | 494 species |
| usable spectra | **472 (95.5%)** |
| with actual census size | 281 |
| on the phylogeny | 276 |
| failed | 22 — 3 whose own assembly is suppressed at NCBI; 19 with no usable alignment among 3 nearest relatives |

## Result

Asymmetry is negative at baseline — **median −0.112, mean −0.077, sd 0.123**, only
22.5% of species positive. That is expected: vertebrate mutation is AT-biased, so
GC→AT exceeds AT→GC before any conversion bias. gBGC shifts the distribution up.

**gBGC intensity rises with census size:**

| model | log Nc slope | p |
|---|---|---|
| PGLS-IC, Nc alone (n=281) | **+0.0103** | **0.0031** |
| PGLS-IC, Nc + distance (n=281) | **+0.0090** | **0.0098** |
| PGLS-IC, rank-1 outgroups only (n=276) | **+0.0084** | **0.016** |
| PGLS-IC, congeners only, distance near-constant (n=63) | **+0.0117** | **0.013** |
| raw OLS, Nc + distance | +0.0000 | 0.97 |

Effect size: +0.0090 per decade × ~8 decades of census size = **+0.072**, moving a
typical species from −0.112 to about −0.040. Not marginal.

## The confounder that had to be controlled

Asymmetry also rises with **outgroup divergence distance** (+0.055/decade,
p = 0.0013), and distance dominates the raw OLS (p = 1.5×10⁻¹⁶). Mechanically:
distant outgroups accumulate more substitutions, more multiple hits, and a larger
contribution from the outgroup's own spectrum. Nc and distance are uncorrelated
(ρ = +0.06), so this is a genuine control, not collinearity masking one effect
with another. Nc survives it (p = 0.0098).

Two independent framings agree: the joint model with distance controlled, and the
congener-only subset where distance is held nearly constant (0.0004–0.038,
median 0.0058).

## Honest limitations

1. **The signal lives in the phylogenetic contrasts.** Raw OLS is null. That is
   where a real effect should appear if it is a within-clade phenomenon, but it
   means the uncorrected cross-species pattern is dominated by the distance
   artifact. A skeptic can reasonably ask for a design that does not depend on
   PGLS to surface the effect.
2. **Significance is modest** (p ≈ 0.01–0.016), not overwhelming.
3. **Pairwise spectra average two lineages.** A species-vs-outgroup spectrum
   contains changes on both branches since their split, not the study species'
   branch alone. With close outgroups this is small; the congener subset tests it.
4. **22 species (4.5%) are missing**, 3 of them irrecoverably (their assembly was
   suppressed at NCBI after a contamination screen).
5. **Coverage improvement did not drive the result** — the 15 fallback-outgroup
   species change the joint slope from +0.0084 to +0.0090, i.e. essentially nothing.

## What this establishes

The one test with a clean null, calibrated against mutation spectrum, and immune
to linked selection comes out **in the predicted direction on the theoretically
correct axis**: more GC-biased conversion in larger populations. This is the
first result in the project that does so, after three candidate signals
dissolved (the 10-species pilot's `f`, the full composition test, and the
unpolarized transversion ratio `R`).

It should be reported as **supportive but not conclusive**, and paired with the
explicit null from the composition analysis rather than replacing it.

## Provenance

- `results/vgp500/v1/divergence.tsv` — 472 rows, all `validated=yes`
- outgroup rankings: `/tmp/outgroups3.tsv` (regenerate with `select_outgroups.R`)
- cached PAFs and 1:1 files: `/moosefs/erikg/vgp/pri_alt/divergence/`
