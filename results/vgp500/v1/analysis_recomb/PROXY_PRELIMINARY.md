# Within-genome gBGC: map-free proxy test (preliminary)

## Why a proxy

The published fine-scale maps are not reachable in a usable form here:

- **zebra finch** (Singhal 2015 LDhelmet rho): only in Dryad doi:10.5061/dryad.fd24j,
  API returns 401 without a bearer token and the file-stream endpoint returns 403.
  The author's GitHub repos hold processing scripts, not the rho output.
- **chicken** (mrtnj/lifted_recombination_maps): ships R scripts and expects the
  source supplements to be fetched manually; no data in the repo.
- **stickleback** (Kivikoski/NSP_V7): the map is in contig coordinates
  (`chrIII.c6`) while the supplied genome is chromosome-level (CHR1-CHR21); the
  contig-to-chromosome offsets and orientations are not supplied, so the map
  cannot be placed without an additional chain.

So this uses two standard proxies for recombination rate that need no map:
smaller chromosomes carry more cM/Mb, and positions nearer chromosome ends
recombine more than middles.

## Method

`analysis/recomb_proxy_test.R` on 10 Mb windows from `bin/window_classes`:
statistic = GC-class-changing / GC-class-conserving substitutions per window
(AG+CT+AC+GT) / (AT+CG), CpG-heavy windows excluded (cpg fraction < 0.20),
requiring >20 kb aligned and >100 conserving substitutions.

**Predicted direction:** gBGC erases GC-changing heterozygosity, so higher
recombination should give a LOWER ratio. A positive correlation of the ratio with
chromosome size therefore means small, high-recombining chromosomes are more
depleted -- the direction conversion predicts.

Window size had to be raised from 500 kb to 10 Mb: the exact-1:1 alignment covers
only ~2 kb per 500 kb window (median), leaving ~10 conserving substitutions per
window, far too few for a ratio.

## Results

| species | usable windows | chromosomes | ratio vs log chr size | ratio vs relative position |
|---|---|---|---|---|
| zebra finch | 1,377 | 39 | **+0.504 (p=1.1e-89)** | +0.371 (p=4.3e-46) |
| chicken | 595 | 87 | **+0.355 (p=3.9e-19)** | +0.316 (p=3.2e-15) |
| stickleback | 762 | 29 | +0.034 (p=0.34) | -0.097 (p=0.008) |

Zebra finch quartile medians by chromosome size, smallest to largest:
**3.56, 4.47, 4.54, 4.59**. The smallest chromosomes show the strongest
depletion of GC-changing substitutions.

## Honest assessment

**Supportive but weak.** Three problems:

1. **The position proxy is inconsistent.** Chromosome ends should recombine most
   and therefore be most depleted, but finch and chicken show the opposite sign
   (higher ratio toward ends). Only stickleback shows the predicted sign. A single
   consistent mechanism should move both proxies the same way; they do not.
2. **Both proxies are confounded.** Small chromosomes differ from large ones in GC
   content, repeat content and assembly quality, all of which shift the
   substitution-class ratio independently of conversion. Excluding CpG-heavy
   windows addresses only one of these.
3. **Nothing here is a recombination map.** Chromosome size and position explain
   recombination only crudely; a real cM/Mb or rho track is needed before this can
   be called a test.

## What would make it decisive

A fine-scale map joined to our coordinates. Concretely:
1. obtain each map's source assembly FASTA (finch: taeGut1; chicken: GRCg6a;
   stickleback: the v7 contig set),
2. align it to our accession-level assembly with the existing `sweepga` binary,
3. project the map through that alignment onto our windows,
4. then test the within-genome gradient properly, with GC content and repeat
   content as covariates.

Step 2 is cheap (genomes are 0.4-1 Gb; minutes each). The blocker is step 1 for
finch, where the rho output itself is behind an authentication wall.
