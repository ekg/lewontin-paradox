# Feasibility: within-genome recombination test for gBGC

Status: feasibility assessment only. No test was run; no data were modified.
Scope: can a *within-genome* test (local recombination rate vs AT→GC bias / GC
content, inside one genome, no outgroup) be run on this project's VGP-500
primary/alternate assembly corpus?

## 0. Species bookkeeping (read this first)

The 8 priority species were checked against
`/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv` (464 rows, read in full).

| priority species | in primary dataset? |
|---|---|
| *Taeniopygia guttata* (zebra finch) | **yes** |
| *Gallus gallus* (chicken) | **yes** |
| *Gasterosteus aculeatus* (three-spined stickleback) | **yes** |
| *Danio rerio* (zebrafish) | **yes** |
| *Parus major* (great tit) | **no** |
| *Mus musculus* (house mouse) | **no** |
| *Homo sapiens* (human) | **no** |
| *Oryzias latipes* (medaka) | **no** |

The primary set is 463 of 515 species (manuscript, methods), so absence from the
primary file very likely means absence from the corpus altogether — *researcher
inference*, not verified by reading `full.tsv` (1,044 rows, not enumerated).
Practical consequence: only **4** of the 8 priority species can carry this test,
and mouse/human — the two genomes with the best fine-scale maps in existence —
carry **none** of our data.

## 1. Map inventory

| species | map source + url | resolution | format / machine-readable | joinable to our per-position coordinates? | usable? |
|---|---|---|---|---|---|
| *Taeniopygia guttata* | Singhal et al. 2015 LDhelmet fine-scale maps, raw output at Dryad https://datadryad.org/dataset/doi:10.5061/dryad.fd24j (index: https://przeworskilab.com/data/); pedigree map Backström et al. 2010 https://pmc.ncbi.nlm.nih.gov/articles/PMC2847751/ | **(c)** kb-scale | plain text rho per interval, block penalty 5 and 100; yes | yes after liftover map-assembly → our pri accession (assembly version of the Singhal map **not confirmed**) | **yes — best case** |
| *Gallus gallus* | Groenen et al. 2009 SNP linkage map (Galgal2) https://pmc.ncbi.nlm.nih.gov/articles/PMC2661806/; Elferink et al. 2010 (Galgal3) https://bmcgenomdata.biomedcentral.com/articles/10.1186/1471-2156-11-11; both lifted, with R scripts incl. a 500-kb-window script, at https://github.com/mrtnj/lifted_recombination_maps | **(c)** per-window (500 kb) achievable, built from marker-level maps | repo ships **scripts, not data**; source maps are supplement XLSX → semi-manual | yes, needs GRCg6a (or Galgal4) → VGP chicken accession liftover | **yes, with plumbing** |
| *Gasterosteus aculeatus* | Kivikoski et al. 2021/2022 Lep-MAP3 sex-specific high-density maps (~15 kb mean marker spacing, stickleback v4) https://www.nature.com/articles/s41437-022-00585-3, maps at https://github.com/mikkokivikoski/InverseMappingFunctions; LDhelmet landscape, Shanfelter et al. 2019 https://pmc.ncbi.nlm.nih.gov/articles/PMC6553505/; pedigree maps, Venu et al. 2024 https://www.nature.com/articles/s41559-024-02434-4 | **(c)** fine-scale | marker tables in a git repo; yes | yes, needs v4 → our stickleback accession liftover | **yes** |
| *Danio rerio* | MareyMap Online curated DB (physical + genetic maps, interpolated local rate) https://pmc.ncbi.nlm.nih.gov/articles/PMC5737613/ · https://lbbe-shiny.univ-lyon1.fr/MareyMapOnline/; pedigree/RAD maps https://doi.org/10.1093/genetics/160.2.649, https://ncbi.nlm.nih.gov/pmc/articles/PMC3178105/, https://doi.org/10.1371/journal.pone.0040701 | **(c) coarse** — interpolation limited by marker density (hundreds–thousands of markers) | R package `MareyMap` (CRAN); yes | only after liftover from an obsolete assembly; marker density too low for <1 Mb features | **marginal / not recommended** |
| *Homo sapiens* | deCODE average/maternal/paternal maps, hg38 bigWig https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=recombAvg; legacy 10-kb bins https://www.decode.com/addendum/; pyrho 26-population maps (hg19/hg38) https://zenodo.org/records/11437540 · https://github.com/popgenmethods/pyrho; T2T-CHM13 https://github.com/mccoy-lab/1kgp_chm13_maps | **(c)** kb-scale | bedGraph/bigWig/text; yes | moot — no human pri/alt pair in our data | **no data** |
| *Mus musculus* | Booker et al. 2017 population LD map https://academic.oup.com/genetics/article/207/1/297/5930738; Wooldridge & Dumont 2022 LDhelmet multi-population https://pmc.ncbi.nlm.nih.gov/articles/PMC9825251/; Brunschwig et al. 2012 hotspots https://pubmed.ncbi.nlm.nih.gov/22562932/ | **(c)** kb-scale | tables/supplements; yes | moot — no mouse pri/alt pair in our data | **no data** |
| *Parus major* | van Oers et al. 2014 replicated high-density maps (6,554 SNPs, 32 LGs, 2,010 cM) https://www.nature.com/articles/hdy2013107 · https://pmc.ncbi.nlm.nih.gov/articles/PMC3931172/ | **(b)→(c)** marker-level cM | supplementary tables; yes | moot — no great tit pri/alt pair in our data | **no data** |
| *Oryzias latipes* | 2000 linkage map (1,354.5 cM, 24 LGs) https://pubmed.ncbi.nlm.nih.gov/10747068/; 1995 map ~3.1 cM/Mb https://pubmed.ncbi.nlm.nih.gov/7670603/; MareyMap DB entry (see zebrafish row) | **(c) coarse**, no fine-scale map found | tables; yes | moot — not in primary data; also weakest map | **no data + weak map** |

**Species with a usable fine-scale map that also carry our data: 3** — zebra finch,
chicken, stickleback (zebrafish is a marginal 4th; great tit, mouse, human,
medaka are excluded for lack of data, not for lack of maps).

## 2. What we have vs. what the test needs

Have (`results/vgp500/v1/variant_classes/full.tsv`, 1 row per pair × direction):
`matches, mismatches, target_cols, pi_snv, gc_changing, gc_conserving, classified,
cpg_mismatches, n_AC n_AG n_AT n_CG n_CT n_GT, cpg_*, noncpg_*, f_gc_changing*`.
All of it is **per species, genome-aggregate**. There is no `chrom/start/end`
anywhere, so **zero** of it can be joined to a recombination map.

Need: per-window (`pair_id, chrom, start, end`) counts of the six CpG-excluded
site classes + callable bases + window GC, emitted by the same
bin-cluster/vc_count pass over the pri/alt alignments.

Cost of producing that windowed output (*researcher inference* — the
bin-cluster/vc_count code was not reachable on any path I could read, so
throughput is an assumption, not a measurement):

- Corpus totals: 523 pairs × 2 directions ≈ 1,046 alignments; observed
  `target_cols` in the rows inspected ranges 0.25–1.45 Gbp (median ≈ 0.7 Gbp);
  ⇒ order **0.5–1 Tbp** of aligned sequence for a full re-run.
- The test only needs the 3 usable species: zebra finch ≈ 1.1 Gbp, chicken ≈ 1.0 Gbp,
  stickleback ≈ 0.46 Gbp ⇒ **≈ 2.6 Gbp/direction, ≈ 5 Gbp total**.
- At 5–20 Mbp/s/core (streaming re-scan), that is **≈ 250–1,000 core-hours** for
  all three → ~1–2 days on 32 cores; one species is a few hours. Engineering to
  add the window column, re-run three species and QC: **1–2 days**.
- Full-corpus re-run, if ever wanted: ≈ 25,000–100,000 core-hours (weeks of
  cluster time) — *not* required for this test.

## 3. Concrete join path

1. Map → windows: BED of `chrom, start, end, cM_per_Mb` for the species, lifted
   with `liftOver` from the map's assembly to the **VGP pri accession used in that
   pair** (accession is in `full.tsv$asm_query/asm_target`; liftover chains for
   taeGut→bTaeGut and GRCg6a→VGP-chicken are **not yet verified**).
2. Counts: windowed vc_count output →
   `results/vgp500/v1/analysis_recomb/windows/<species>.tsv`
   with columns `pair_id, chrom, start, end, n_AC, n_AG, n_CT, n_GT, n_AT, n_CG, cpg_mismatches, callable`.
3. Join: `(species, chrom, midpoint)` → `GenomicRanges::findOverlaps` or a
   `data.table` rolling join; aggregate to 100 kb–1 Mb bins with ≥ N informative sites.
4. Statistic (R):
   `A = (n_AC + n_AG - n_CT - n_GT) / (n_AC + n_AG + n_CT + n_GT)` (GC-increasing
   minus GC-decreasing, CpG-masked) and, preferably, the composition-controlled
   form `R = pi_W_S / pi_conserving`; then
   `lm(A ~ log10(cM_per_Mb) + chrom)` with chromosome-block bootstrap CIs.

## 4. Verdict

**The test can run, but only in 3 species, and only as a weaker test than the
cross-species one might suggest.**

- Yes: zebra finch, chicken, stickleback each have a published map at ≤ 500 kb
  (zebra finch kb-scale), machine-readable, liftable in principle.
- No: 500-species coverage; no mouse/human; no great tit; medaka and zebrafish
  are species-level-only in practice.
- The binding constraint is **not statistics** (zebra finch π ≈ 0.013 ⇒ ~900
  heterozygous sites per 100-kb window; ~10⁴ windows per genome ⇒ ample power for
  a few-percent class shift — inference). It is (i) missing windowed output and
  (ii) liftover + map provenance.
- **Binding caveat a within-genome design does *not* remove:** our pri/alt
  comparison is unpolarised. "GC-increasing" can only mean "alt allele is GC
  relative to pri allele", so any lineage-of-assembly or assembly-quality gradient
  that covaries with the recombination landscape (telomeres are both GC-rich and
  high-recombination in birds) enters as a bias. Mitigations: run both directions
  and require sign agreement after flipping; model window GC, CpG density, gap
  fraction, and map-mappability as covariates; use composition-conserving classes
  as an internal null.
- **Second caveat:** within one diploid genome there are no allele frequencies, so
  the classical gBGC signature (DAF/SFS skew, Glémin et al. 2015) is out of reach.
  The observable is heterozygosity *by mutation class*. Under gBGC the sharpest
  prediction for such data is a **depression of AT↔GC heterozygosity relative to
  composition-conserving heterozygosity** in high-recombination windows
  (γ = 4N_e·u·δ, u ∝ local c), not an AC-vs-GT count excess (that is mutational
  bias) — *researcher inference from standard gBGC theory*; it should be fixed
  before any code is written.

**Single most useful next action:** emit windowed vc_count output for **zebra
finch only** (100-kb windows, 40 kb step, both directions), lift the Singhal
LDhelmet map to the zebra finch VGP pri accession, and fit
`A ~ log10(cM/Mb) + chrom`. One species answers whether the sign is present at
all; only then is chicken/stickleback replication worth the engineering.

## 5. Expected effect size if it runs

Standard gBGC treatment: s_eff = u·δ per site per generation, γ = 4N_e·u·δ; the
W→S vs S→W substitution-rate ratio is `e^γ`, and with u proportional to local
crossover rate, doubling local recombination doubles γ. The sign is unambiguous;
the magnitude is modest. Two anchors: in the collared flycatcher, W→S
substitutions are 46% of 4-fold-site substitutions against 25% for S→W, and those
proportions shift monotonically with recombination bin (Bolívar et al. 2016,
https://pmc.ncbi.nlm.nih.gov/articles/PMC4693978/); mean rates of 1.39 cM/Mb
(human) vs 3.98 cM/Mb (chicken) go with GC3–recombination correlations in both
species (Rousselle et al. 2018, https://doi.org/10.1093/molbev/msy243). Expect a
**few-percent shift in the W/S class ratio (or ~0.5–2% GC) between the top and
bottom recombination deciles** — detectable across thousands of windows in one
genome, but far too small to detect in the aggregate per-species table we
currently have. Note also that the naive parameter values used elsewhere in this
project (u ≈ 1.8e-3, δ ≈ 0.18, N_e ≈ 10⁴ ⇒ γ ≈ 13) over-predict by orders of
magnitude unless self-limitation is invoked; a within-genome fit would therefore
be a test of the *relative* gradient, not of γ's absolute value.

## 6. Residual risks / open items

1. bin-cluster/vc_count source not inspected — cost figures are assumption-based.
2. Map→VGP accession liftover chains unverified for all three usable species.
3. Singhal 2015 map's reference assembly version unconfirmed from the Dryad record.
4. `full.tsv` aggregate definitions are not self-evident: for the kakapo pair
   `gc_changing = 405,892` against `gc_conserving = 88,458` (sum = `mismatches`)
   suggests "gc_conserving" also absorbs composition-conserving transversions,
   which would make a 4.6:1 AT→GC excess implausible for an unpolarised diploid
   comparison. The mapping from these columns to the manuscript's reported
   asymmetry (~+0.02) is **unverified** and must be pinned down first.
5. Absence of mouse/human/medaka/great tit from the *whole* corpus is inferred
   from primary-set composition, not enumerated over `full.tsv`.
6. "No fine-scale map for medaka" is a search-summary claim: the source
   (https://doi.org/10.1002/ece3.74383) returned HTTP 403 and `source_check`
   returned *missing-evidence* (confidence 0.20). Treat as unverified.

## 7. Resolution of residual risk #4 (added by supervisor)

Risk #4 questioned whether `gc_changing/gc_conserving = 4.6:1` is implausible on
the grounds that it implies a 4.6:1 AT->GC excess. It does not: both transitions
(AG and CT) are GC-class-changing, so this ratio is the *expected* consequence of
transition bias, not an excess of GC-increasing change.

Verified against 200 species in `full.tsv`: observed median
`gc_changing/gc_conserving = 4.38`, and the expected value is
`(2*a1 + 2*a2)/(2*a2)` with a1 = ts/2, a2 = tv/4, giving 4.00 at ts:tv = 1.5:1,
5.00 at 2:1 and 6.00 at 2.5:1. The observed 4.38 sits in that range.

So the column definition (`gc_conserving` = AT + CG transversions) is correct,
and the mapping to the manuscript's asymmetry is consistent. Risk #4 is closed.
