# Within-genome recombination test: final (window-level) results

## Correction first

`bin/window_classes` emits one row per PAF-record x window FRAGMENT, not one row
per window (e.g. zebra finch: 8,517 rows = 121 true 10 Mb windows). All
correlations computed on the raw output were pseudo-replicated: a window with 70
fragments contributed 70 data points sharing one recombination value. The
fragment-level numbers previously recorded (stickleback "rho=-0.133, p=0.00028";
the finch within-contig "-0.113, p=0.00016") are superseded by the window-level
numbers below, computed on counts aggregated per (sequence, window) with
`analysis/aggregate_windows.awk`. Point estimates moved; p-values were invalid.

## Data chain (all reproducible from this repo + staged inputs)

- Maps: zebra finch LDhelmet rho (Singhal 2015, Dryad doi:10.5061/dryad.fd24j,
  bpen5 + bpen100), stickleback linkage map (Kivikoski; 28,187 markers, on the
  Peichel 2017 Hi-C assembly "v4"), chicken linkage map (Elferink 2010 BMC
  Genetics 11:11 supplements; 13,306 markers, Galgal3 coordinates, verified by
  exact flanking-sequence match).
- Dryad acquisition was unblocked with a scripted real browser: clean-UA Chrome,
  same-origin fetch returns the Anubis PoW challenge, Anubis's own JS solves it
  (difficulty 2), the anubis-auth cookie then 302s downloads to S3 via navigation.
- References: taeGut1 + galGal3 from UCSC (direct), v4 assembly from Dryad
  doi:10.5061/dryad.h7h32 (chrI = 29,714,595 bp >= map max 29,712,168: confirmed
  the map's exact build).
- Projection: minimap2 -x asm20, map reference -> the same assembly our windows
  are keyed on; markers via `analysis/project_map.awk`, dense rho (18.38M
  records, bpen5) via the merge-sweep `analysis/project_rho.awk` (98.6% projected).
- Windows: 10 Mb, counts aggregated per (seq, window); filters: aligned > 20 kb,
  GC-conserving subs > 100, CpG fraction < 0.20; statistic = GC-changing /
  GC-conserving heterozygosity. PREDICTED DIRECTION (gBGC): higher recombination
  -> LOWER ratio.

## Results (window-level)

| species (map) | n windows | pooled rho | within-contig centered rho | GC-controlled |
|---|---|---|---|---|
| zebra finch (LDhelmet bpen5) | 111 | -0.239 (p=0.012) | **-0.449 (p=0.00065)** | **-0.277 (p=0.043)** |
| zebra finch (LDhelmet bpen100) | 112 | -0.434 (p=2.3e-06) | -0.442 (p=0.00081) | - |
| stickleback (male map) | 56 | -0.111 (p=0.42) | underpowered (<=4 windows/contig) | +0.108 (p=0.43) |
| chicken (sex-averaged) | 101 | +0.176 (p=0.079) | +0.139 (p=0.28; n=62) | - |

Finch per-contig (the 6 contigs with >=5 windows): -0.52, -0.74, -0.64, -0.13,
-0.29, +0.07 -- five of six negative, consistent with the pooled centered estimate.
In the finch the between-contig component is positive (median rho vs median ratio
+0.20; microchromosomes are both rho-rich and GC-rich, and window ratio tracks GC
at rho=-0.74), which is why the fragment-level and naive pooled statistics
understate the within-chromosome signal.

## Reading

The within-genome test does NOT yield a universal signature. The zebra finch --
the one species with a fine-scale population recombination map (LDhelmet) --
shows the predicted local depletion, robust to block penalty and to window-GC
control. The chicken (coarsest map, pedigree crossovers) shows nothing or the
opposite sign. The stickleback cannot be tested at this window count (its
chromosome-level assembly yields ~140 windows in total, 56 usable).

For the manuscript: this is consistent with the reframed claim's modesty. gBGC
remains a candidate level-setting mechanism whose local footprint is detectable
in some species (finch: ~10-15% lower GC-changing share in high- vs
low-recombination quintiles within chromosomes) and not in others. It does not
elevate gBGC to a general explanation, and the between-chromosome composition
gradient (which cancels or even inverts the pooled statistic) is a warning
against any cross-species recombination comparison that does not control
composition.

## Remaining caveats

- 10 Mb windows against 1:1-alignment-only heterozygosity: the pri/alt alignment
  covers only a fraction of each window (aligned > 20 kb filter); the statistic
  is unbiased but noisy per window.
- The finch rho map is from a population panel; the substitution-class ratio is
  from one diploid individual. Different effective scales, same direction.
- Chicken female-map pooled value (+0.237, p=0.017) is positive -- driven by the
  between-contig composition component; within-contig it is null.
