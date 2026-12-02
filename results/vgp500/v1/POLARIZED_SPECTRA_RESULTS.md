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

## Result — and its subsequent failure

**Superseded. The headline below did not survive stratification; see "Why it
fails" immediately after.**

Initial result: gBGC intensity appeared to rise with census size.

| model | log Nc slope | p |
|---|---|---|
| PGLS-IC, Nc alone (n=281) | +0.0103 | 0.0031 |
| PGLS-IC, Nc + distance (n=281) | +0.0090 | 0.0098 |
| PGLS-IC, rank-1 outgroups only (n=276) | +0.0084 | 0.016 |
| raw OLS, Nc + distance | +0.0000 | 0.97 |

Contrast diagnostics looked reassuring: 0 sign flips across 280 leave-one-out
fits, slope confined to +0.0059..+0.0144, so no single contrast carried it.

### Why it fails

Decomposing by clade removed the effect everywhere it was checked:

| stratum | n | slope | p |
|---|---|---|---|
| mammalia, all | 93 | +0.0156 | 0.0060 |
| birds, shallow half | 58 | +0.0027 | 0.77 |
| birds, deep half | 56 | −0.0062 | 0.56 |
| **mammals, shallow half** | 45 | +0.0036 | **0.55** |
| **mammals, deep half** | 48 | +0.0050 | **0.69** |
| mammals, congeners only | 25 | +0.0030 | 0.46 |
| birds, congeners only | 21 | +0.0056 | 0.19 |

The root cause is a confound that the global control could not see:

| subset | rho(log Nc, outgroup distance) | rho(distance, asymmetry) |
|---|---|---|
| all (n=281) | +0.062 (p=0.30) | +0.589 |
| mammalia (n=93) | **+0.312 (p=0.0023)** | **+0.684** |
| aves (n=114) | −0.132 (p=0.16) | +0.622 |

Globally Nc and outgroup distance are uncorrelated, so the joint model passed.
**Within mammals they correlate at p=0.002**, and outgroup distance drives
asymmetry at rho=0.68. The mammal signal was distance leaking through a
within-clade correlation, not an Nc effect. Birds show nothing because their Nc
is not correlated with distance (rho=-0.13) — there is no confound to exploit.

This is a Simpson's-paradox failure: a global collinearity check does not
license a global control when the collinearity is clade-specific.

### Ruled out: rapid avian radiation

A plausible alternative was that birds' explosive radiation leaves shallow
internal branches and incomplete lineage sorting, randomizing polarization. The
data rules this out as a power problem: birds have comparable contrast variation
in census size (x-sd 12.8 vs 15.2) and **larger** variation in asymmetry
(y-sd 0.88 vs 0.67) than mammals, yet no slope. Internal branch lengths are
similar (median 0.0064 birds vs 0.0079 mammals). The bird null reflects the
absence of an Nc-distance confound, not weak signal.

## What the statistic is still good for

The design remains correct in principle — polarized spectra have a clean null of
zero, are immune to linked selection, and are calibrated against mutation
spectrum differences. What it lacks is a comparison design in which outgroup
distance is not correlated with census size. Possible fixes:

1. **Fixed-distance design.** Compare every species to outgroups at a matched
   divergence (e.g. 1-2% only), or use contrasts between pairs binned by
   distance.
2. **Three-taxon polarization.** Use two outgroups to polarize substitutions on
   the study species' terminal branch alone, removing the two-lineage averaging
   and reducing sensitivity to how distant the outgroup is.
3. **Multiple alignment (MSA).** VGP's 577-way Cactus alignment gives
   branch-specific spectra directly, which is exactly the quantity wanted and
   does not require choosing an outgroup per species.

Until then this analysis provides **no evidence** for the gBGC prediction on the
census-size axis.

## Provenance

- `results/vgp500/v1/divergence.tsv` — 472 rows, all `validated=yes`
- outgroup rankings: `/tmp/outgroups3.tsv` (regenerate with `select_outgroups.R`)
- cached PAFs and 1:1 files: `/moosefs/erikg/vgp/pri_alt/divergence/`

---

# Second correction: a CpG-context orientation bug invalidated all of the above

## The bug

`vc_count` tested CpG context on the **target** sequence, but the driver passed the
PAF's own query/target. Polarity was handled (gc_up/gc_down swapped when the
outgroup was the query), but *which molecule defined CpG* therefore depended on
which direction the pair happened to be stored in. Only 94 of 472 species had CpG
evaluated on the outgroup; **378 had it evaluated on the study species**.

That is not a cosmetic difference. Recomputing with CpG always taken from the
ancestral molecule (`vc_count` now takes an explicit ancestral side and emits
`ord[ancestral][derived]` directly, with no post-hoc flipping):

| quantity | before | after |
|---|---|---|
| median asym_noncpg | −0.112 | **+0.0185** |
| fraction of species positive | 22.5% | **68.2%** |
| sign flipped | — | **216 of 472 (46%)** |
| rho(outgroup distance, asym) | +0.589 | **+0.227** |

Half the dataset changed direction. Every number in the sections above, and the
depletion analysis built on `divergence.tsv`, was computed on corrupted CpG masks
and is superseded by `divergence_v2.tsv`.

## Corrected result: still no reliable evidence

The corrected level is now in the predicted direction and the distance confound is
much weaker, which looked encouraging. It does not survive scrutiny.

| group | n | rho (p) | PGLS slope (p) | PGLS + distance (p) |
|---|---|---|---|---|
| all | 281 | +0.085 (0.157) | **+0.0089 (1.8×10⁻⁵)** | +0.0086 (3.4×10⁻⁵) |
| mammalia | 93 | +0.223 (0.032) | +0.0039 (0.195) | +0.0037 (0.223) |
| aves | 114 | −0.180 (0.055) | +0.0034 (0.328) | +0.0025 (0.499) |
| actinopterygii | 17 | −0.256 (0.322) | −0.0060 (0.515) | −0.0047 (0.644) |

Aggregate p = 1.8×10⁻⁵, but **no clade reproduces it**, and birds trend negative.

The aggregate is a small-number-of-contrasts artifact, which leave-one-out cannot
detect because it only measures single-point influence:

| | slope | p |
|---|---|---|
| full (n=280) | +0.00886 | 1.8×10⁻⁵ |
| drop 5 largest |x| contrasts | +0.01075 | 7.9×10⁻⁵ |
| **drop 10 largest** | **+0.00358** | **0.24** |
| drop 20 largest | +0.00349 | 0.35 |
| drop 50 largest | −0.00829 | 0.10 |

Top 10 contrasts carry 65% of the squared signal, top 20 carry 78%. These are the
deep between-clade contrasts. LOO reports 0 sign flips across 280 fits, which is
technically true and substantively misleading.

## Final verdict

**No reliable evidence that gBGC intensity scales with census size in this
dataset.** Two independent analyses (pairwise polarized spectra; polymorphism vs
divergence depletion) agree on that, and both fail the same way: an aggregate
signal carried by a handful of deep contrasts, with no clade reproducing it and
outgroup distance entangled with Nc within clades.

What *is* consistently observed is a **level effect**: with the CpG mask fixed,
68% of species show GC-increasing substitution excess (median +0.019). The
mechanism appears present; its scaling with population size does not.

## Remaining valid options

1. **Branch-specific spectra from a multiple alignment.** The pairwise design
   cannot avoid averaging two lineages or choosing an outgroup, and both leak
   into the statistic. The all-to-all PAFs do support three-taxon polarization
   (join A-B and A-C on A's coordinates), which removes the averaging but not
   saturation.
2. **Within-genome recombination test.** The only design with no outgroup and no
   Nc proxy. Needs published linkage maps; limited species but no cross-species
   confound.
3. **Report the level effect only**, with an explicit statement that the Nc
   scaling is undetected, and state the power limitation honestly.
