# Variant-class pilot: site-class-resolved heterozygosity

Pilot of the variant-classification approach on 10 pairs spanning π = 0.0019–0.044.
Purpose was twofold: validate the pipeline against the committed π artifacts, and
test whether the statistic that discriminates gBGC from linked selection produces
a usable signal at all.

## Why the statistic

`vgp500_pi.py` counts mismatches from the `cg:Z` CIGAR and never inspects a base,
so it cannot say what kind of difference each mismatch is. `vgp500_variant_classes.py`
walks the same enforced 1:1 alignments and compares bases, splitting every counted
mismatch into six unordered classes:

| class | substitution | gBGC acts? |
|---|---|---|
| AG, CT | transitions | **yes** (GC class changes) |
| AC, GT | transversions | **yes** (GC class changes) |
| AT, CG | transversions | no (GC class conserved) |

gBGC acts only on heterozygotes whose alleles differ in GC class. AT and CG sites
are structurally immune: conversion between two weak alleles, or two strong ones,
carries no bias. Linked selection, in contrast, is blind to GC class. Therefore

* **gBGC** predicts the fraction of heterozygotes that are GC-changing falls as
  population size grows;
* **linked selection** predicts no change in that fraction, only in the total.

This is the one test that separates the paper's mechanism from its main rival, and
it needs no gene annotation — only reference/alternate base identities plus one
flanking base for CpG context.

CpG context is counted separately because methylated-CpG deamination (C→T) is
hypermutable in many vertebrates and would otherwise be read as GC-changing signal.

**Caveat on what this data can be.** pri/alt gives two haplotypes from one
individual, so this is a heterozygous-site catalogue — one diploid genotype per
position. It is not a population sample: there is no allele frequency spectrum, no
SFS, no Tajima's D. Every site is het (frequency 0.5) or homozygous. Variant
*density and class* are measurable; allele *frequencies* are not.

## Validation

All 20 directions (10 pairs, both alignment directions) reproduce the committed
`pi_per_pair_qc.tsv`/`.complete.json` values **exactly** — `mismatches`, `matches`
and `target_cols` match to the unit, and every counted mismatch receives a class
(`unclassified = 0`). Class counts agree between alignment directions to within 2%
for the reference pair (Vulpes: AG ratio 0.9998, CT 1.0053, AT 1.0082, CG 1.0051).

Cost: ~65 s and 35 MB RSS per direction, so ~19 h serial for 527 pairs, ~1–2 h at
16-way parallelism, plus assembly download.

## Result

| species | π_snv | f_GC-changing | π_GC-changing | π_GC-conserving | ratio | CpG % |
|---|---|---|---|---|---|---|
| Dromiciops gliroides | 0.00186 | 0.8020 | 0.001490 | 0.000368 | 4.05 | 6.9 |
| Vulpes vulpes | 0.00315 | 0.7983 | 0.002514 | 0.000635 | 3.96 | 13.4 |
| Marmota flaviventris | 0.00463 | 0.7973 | 0.003692 | 0.000939 | 3.93 | 9.3 |
| Zootoca vivipara | 0.00623 | 0.8098 | 0.005045 | 0.001185 | 4.26 | 12.2 |
| Arripis georgiana | 0.00717 | 0.7526 | 0.005395 | 0.001774 | 3.04 | 9.8 |
| Mesoplodon bidens | 0.00843 | 0.7289 | 0.006147 | 0.002286 | 2.69 | 8.9 |
| Sylvia borin | 0.00979 | 0.8140 | 0.007967 | 0.001821 | 4.38 | 10.7 |
| Eleutherodactylus coqui | 0.01337 | 0.7975 | 0.010665 | 0.002708 | 3.94 | 11.7 |
| Gobius niger | 0.01655 | 0.7461 | 0.012344 | 0.004202 | 2.94 | 10.2 |
| Mus musculus | 0.04408 | 0.6590 | 0.029051 | 0.015029 | 1.93 | 11.5 |

The fraction of heterozygotes that are GC-changing falls from ~0.80 to 0.66 across
the π range, and the GC-changing/GC-conserving ratio falls from ~4.0 to 1.9. The
direction is that predicted by gBGC.

**But the evidence is weak and must not be oversold:**

- Spearman ρ(π, f) = −0.515, **p = 0.128**, n = 10 — not significant.
- The rank correlation is driven by the highest-π species: dropping *Mus musculus*
  (unnaturally diverse lab strain) gives ρ = −0.333, p = 0.381.
- A log-linear fit does reach significance (slope −0.091 per decade, p = 0.020,
  R² = 0.51), so the conclusion depends on the model chosen. That is a fragile signal.
- The pattern looks more like two clusters (low-π ≈ 0.80, high-π ≈ 0.73–0.75) than
  a clean gradient, with *Sylvia borin* an outlier at 0.814 despite mid-range π.
- **Mutation-spectrum confound.** f is dominated by the underlying mutation spectrum,
  which varies among species for reasons unrelated to gBGC (transition bias, CpG
  content, life history). Counting CpG separately helps but the pilot does not yet
  exclude CpG sites from the headline statistic, nor does it polarise substitutions
  with an outgroup. A defensible claim needs the CpG-excluded version and ideally a
  per-species mutation-spectrum baseline.

## What the pilot establishes

1. The pipeline is correct — exact reproduction of the published π artifacts on
   every one of 20 directions, which is a stronger check than agreement to 1%.
2. The approach is affordable — ~1–2 h for the full 527 pairs at 16 workers.
3. The discriminating statistic is measurable and moves in the predicted direction.
4. Two traps were caught cheaply: the PAFs reference **NCBI-distributed** assemblies
   (`GCA_x#0#CONTIG`), not GenomeArk's curated haplotypes (`SUPER_1`); and direction
   keys are not uniform across the run (`a_as_query`/`b_as_query` for newer pairs,
   `pri_as_query`/`alt_as_query` for older ones), so the query assembly must be read
   off the PAF rather than assumed.

## Next

Run all 527 pairs (n ≈ 460 species after triage) to get the power the pilot lacks,
compute f excluding CpG sites, and test it against actual census size with PGLS on
the official VGP tree — the same framework already used for π~Nc. Only then is a
claim about gBGC-versus-linked-selection supportable.
