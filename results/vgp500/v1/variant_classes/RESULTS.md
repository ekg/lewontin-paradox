# Site-class-resolved heterozygosity: full run (523 pairs, 511 species)

Implementation: `analysis/vc_count.c` (C, htslib faidx, BGZF random access) +
`analysis/run_variant_classes.sh` + `analysis/variant_class_analysis.R`.
Assemblies stay bgzipped; nothing is decompressed.

## Validation

1042 of 1042 directions (523 pairs) reproduce the committed π artifacts
**exactly** — `matches`, `mismatches`, `target_cols` to the unit against
`.complete.json` — and every mismatch receives a class (4 rows carry a single
stray ambiguity base out of ~10⁸). 1042 rows, 0 failures.

## The test

gBGC acts only on heterozygotes whose alleles differ in GC class; AT and CG
substitutions conserve the class and are structurally immune. Linked selection is
blind to GC class and compresses both equally. So the fraction of substitutions
that are GC-changing should fall with population size under gBGC and stay flat
under linked selection.

CpG context is excluded: methylated-CpG deamination is hypermutable and
GC→AT biased, and CpG share itself varies among species (ρ = −0.27 with π), so it
must be removed before the fraction can be read as a gBGC signal.

## Result

| axis | statistic | PGLS-IC (official VGP tree, n=285) | OLS (n=298) |
|---|---|---|---|
| **diversity (π)** | f_GC-changing, CpG-excluded | slope −0.0419, **p = 2.2×10⁻⁹** | −0.0334, p = 6.6×10⁻⁶, R²=0.07 |
| **diversity (π)** | log(π_GCchg/π_GCcon) | −0.1298, **p = 4.4×10⁻¹³** | −0.0812, p = 9.3×10⁻⁶ |
| **census size (Nc)** | f_GC-changing, CpG-excluded | slope +0.0021, **p = 0.25** | +0.0012, p = 0.39, R²=0.003 |
| **census size (Nc)** | log(π_GCchg/π_GCcon) | +0.0041, **p = 0.39** | +0.0033, p = 0.35 |

**The discriminating test is null on the axis the theory specifies.**

GC-changing heterozygosity declines strongly and robustly with *diversity*
(phylogenetically corrected, p ~ 10⁻⁹), but shows no relationship with *actual
census size* (p = 0.25 and 0.39, R² ≈ 0.003). Census size is the axis the floor
model is written in — the floor depends on Nₑ·uδ, and Nc is its proxy — so this
is the test that matters, and it does not support gBGC-specific depletion.

Why the π association should not be over-read:

1. **It is close to circular.** f is a ratio of substitution classes drawn from the
   same counts as π. A species with relatively more GC-conserving substitutions
   has both higher π and lower f; the correlation does not require gBGC.
2. **Mutation-spectrum confounding.** Species differ in transition bias, CpG
   content and life history, all of which move f independently of conversion.
   Excluding CpG removes the largest single confounder but not all of them.
3. **The two axes disagree in sign.** If gBGC were driving the π association
   through Nₑ, it should appear on the Nc axis, which is only weakly correlated
   with Nc (ρ ≈ 0.12). It does not.

A per-species mutation-spectrum baseline (e.g. divergence-based substitution
spectrum from an outgroup) is the missing control that would let the π-axis
association be interpreted at all. Without it, the honest reading is that this
analysis provides **no evidence** for the gBGC-specific prediction, and a clear
negative on the census-size axis.

## What this implies for the manuscript

The paper's floor claim rests on a *level* argument (the fitted asymptote falls in
the independently derived floor band). This analysis was meant to supply the
independent, mechanism-specific test that separates gBGC from linked selection.
It does not: the site-class composition is flat in census size. The manuscript
should therefore not claim that the site-class test discriminates the two
hypotheses, and should report this null.

## Provenance

- `results/vgp500/v1/variant_classes/full.tsv` — 1042 rows, all C-generated,
  every direction validated against `.complete.json`
- `variant_class_analysis.tsv` — per-species aggregate
- excluded: 4 pairs whose assembly has no sequence at NCBI (suppressed after
  contamination screening)
