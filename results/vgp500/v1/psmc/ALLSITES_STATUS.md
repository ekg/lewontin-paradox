# PSMC all-sites: not viable at acceptable cost

## What was attempted

The demographic-history arm needs Ne(t), because `Ne = pi_gc/(4*mu)` assumes
mutation–drift equilibrium and demographic lag is the main competing explanation
for Lewontin's paradox. PSMC on GC-conserving sites had already failed (52% of
windows hang; theta off by up to 1000x). This attempt used PSMC on ALL sites,
which had been validated once:

  39 x 5 Mb windows, species GCA_003957575.1 (Anolis): theta 0.003418 vs pi 0.0039
  (ratio 0.87). All windows finished in ~1 s each.

## What happened

Piloted on 5 species. For GCA_030035685.1__GCF_030028105.1 the result was
**907 timeouts and 0 completed fits.**

A single window tested directly is not hung -- it is slow, and the rate is
hopeless:

| timeout | output written | completed? |
|---|---|---|
| 60 s | 8,346 B | no |
| 300 s | 28,000 B | **no** |

## Root cause: cost scales with heterozygosity

The window is 5 Mb with **111,000 heterozygous sites (2.2%)**:
571k T, 57k Y, 55k R, 40k W, 44k N. The Anolis windows that succeeded carried
~34,000 het sites (0.68%) -- 3.3x fewer.

PSMC's forward-backward cost scales with the number of heterozygous sites, so
high-diversity species -- which are exactly the ones most informative for a
diversity-floor question -- are the least computable. The one validated run was
low-diversity and is not representative.

## Consequences

1. **The Ne(t) demographic arm is not available.** Separating demographic lag from
   conversion requires Ne(t) and we cannot compute it at this scale.
2. **The limiting factor is not cluster time.** With 111k het per 5 Mb window and
   minutes-to-hours per window, the full set is ~1e4 core-hours of timeouts.
3. **The validated 'all-sites works' claim must be read narrowly:** it worked for
   one low-diversity species. It does not generalise.

## What would be needed instead

- A coalescent method that scales better with het density (e.g. SMC++ which uses
  site-frequency information and is far cheaper per genome), or
- downsampled heterozygosity per window (loses exactly the high-diversity species
  that matter), or
- a different route to demographic history entirely: published Ne trajectories
  for the study species would be cheaper than computing them.

## Decision

PSMC is abandoned. The Ne used in the analysis remains
`pi_gc/(4*mu)` from GC-conserving sites, which is unbiased with respect to gBGC
but assumes equilibrium. That assumption is stated as a limitation rather than
resolved.

## Artifacts retained for the record

- analysis/psmc_stage1.sh, psmc_stage2.sh, psmc_stage3.sh, psmc_common.sh,
  psmc_array.sh, psmc_build_manifest.sh, bin_psmcfa.awk, parse_psmc.awk
- results/vgp500/v1/psmc/windows_all*.tsv (manifests)
- cluster toolchain: tools/htslib-1.19.1, tools/psmc, bin-cluster/{paf2psmc,vc_count}
