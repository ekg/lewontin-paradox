# Phase 3 analytics on the corrected (SweepGA-default) backbone

All statistics recomputed on `ne_gccons_swdef.tsv` (cleaned GC-conserving
heterozygosity) with the divergence table and VGP tree unchanged. Scripts:
`analysis/ne_mu_free_swdef.R`, `analysis/contrast_share_swdef.R` (new),
plus the census join for the composition statistics. Parent session,
2026-12-09 (two worker attempts died on recursive greps into the data tree;
tasks executed in-session instead).

## Task 1 — mutation-free proxy re-check (`analysis/ne_mu_free_swdef.R`)

Replaces the constant-mu Ne by `R_gc = pi_gc / d_gc` (divergence-anchored,
divides out mutation rate). Output:
`results/vgp500/v1/analysis_ne/mu_free_swdef.tsv` (n=428 species with
divergence data).

| clade | n | R_gc PGLS slope | p | const-mu slope | p |
|---|---|---|---|---|---|
| fish | 128 | +0.0580 | 0.027 | +0.1054 | 0.00059 |
| mammalia | 110 | +0.0180 | 0.119 | +0.0392 | 0.0024 |
| aves | 117 | +0.0209 | 0.158 | +0.0453 | 0.0146 |
| amphibia | 19 | −0.0098 | 0.917 | +0.0534 | 0.604 |
| reptilia | 37 | +0.0078 | 0.824 | +0.0573 | 0.350 |

**Reading:** the fish association survives the mutation-free proxy
(p = 0.027, weaker than const-mu but significant). Mammal and bird
associations do **not** survive mu-division (p = 0.12, 0.16): their
const-mu significance is partially attributable to mutation-rate covariation
with Ne. Honest manuscript wording: fish robust to the proxy; mammals and
birds positive under constant mu, mu-dependence not excluded.

## Task 2 — contrast-level diagnostics on the corrected Ne axis
(`analysis/contrast_share_swdef.R`, output `analysis_ne/contrast_share_swdef.tsv`)

| clade | contrasts | PGLS slope | p | top-1 share | top-5 | LOO range | sign flips | drop-5 p |
|---|---|---|---|---|---|---|---|---|
| fish | 139 | +0.0750 | 0.0049 | 17.3% | 51.4% | [+0.042, +0.108] | 0 | 0.047 |
| mammalia | 109 | +0.0392 | 0.0024 | 54.8% | 76.4% | [+0.030, +0.059] | 0 | 3.2e-05 |
| aves | 116 | +0.0453 | 0.0146 | 25.2% | 61.4% | [+0.039, +0.053] | 0 | 0.013 |
| amphibia | 18 | +0.0534 | 0.604 | 25.4% | 80.0% | [−0.012, +0.099] | 1 | 0.68 |
| reptilia | 36 | +0.0573 | 0.350 | 46.6% | 67.4% | [+0.026, +0.095] | 0 | 0.78 |

**Reading:** no LOO sign flips in any reported clade. Fish's signal is
distributed (top-1 17%, like the 18% on the old backbone) and survives
drop-5 (p=0.047). Mammals: one contrast carries 55% of the squared signal
(similar concentration to the old backbone's 57%), **but** on the corrected
Ne the slope now survives dropping the five largest contrasts (p=3.2e-05,
vs old p=0.083) — the earlier leverage-fragility was in part an artifact of
contaminated Ne estimates. Birds: distributed signal, drop-5 p=0.013.

## Task 3 — composition statistics on the corrected census
(`composition_nulls_swdef.tsv`, all-classes census, flagged species excluded)

- Transversion ratio R vs log10 Nc: rho = +0.004, p = 0.95 (n=298) —
  **null, as before** (old p=0.34).
- GC-changing heterozygote share f_gc vs log10 Nc: **no longer null** —
  rho = +0.165 (p=0.0044) CpG-included; rho = +0.175 (p=0.0024) with total
  CpG subtracted (approximate exclusion: the swdef census records total
  `cpg_mismatches` only, not per-class CpG; CpG deamination lands in the
  GC-changing transition classes CT/AG, so subtracting the total from the
  GC-changing numerator is the dominant correction).
  Per-clade: the association is a **mammal-only** gradient
  (mammalia rho=+0.499, p=9.2e-08, n=125; fish rho=−0.104, p=0.56, n=57;
  aves rho=+0.025, p=0.79, n=141).
- Interpretation: the old census's composition null (p=0.25) was an artifact
  of the inflated census (paralog junk is transversion-heavy and loaded the
  low-Nc large-mammal species, masking a real within-mammal spectrum
  gradient). What rises with Nc within mammals is the *polymorphism*
  (heterozygote) class share — a mutation-spectrum / life-history
  correlation, not a gBGC effect: gBGC suppresses GC-changing heterozygotes
  at high Ne, predicting the opposite sign. The substitution-level
  asymmetry statistics (part iii) are polarization-based and unaffected.
  The manuscript does not currently quote the old composition null, so no
  text change is forced; the observation is recorded here and in the
  results file.

## Consequences for the manuscript

- Part (iii) robustness columns now read: fish top-1 17%, drop-5 p=0.047,
  mu-free p=0.027; mammalia top-1 55%, drop-5 p=3.2e-05, mu-free p=0.12
  (does not survive); aves top-1 25%, drop-5 p=0.013, mu-free p=0.16
  (does not survive).
- The "mammals leverage-fragile" claim is retracted on the corrected
  backbone (drop-5 now significant); replaced by "mammal/bird associations
  are constant-mu results; the mutation-free proxy does not confirm them."
