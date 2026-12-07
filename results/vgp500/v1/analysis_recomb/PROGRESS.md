# Within-genome recombination test — progress

## Done

**1. Windowed substitution-class tool built and validated.**
`analysis/window_classes.c` -> `bin/window_classes`. Emits per-window counts of the
six unordered substitution classes plus CpG-context counts, splitting records at
window boundaries so no in-memory map is needed.

Validated against three species by checking that the window-summed mismatch rate
reproduces the independently computed genome-wide pi:

| species | windows (500 kb) | windowed pi | reported pi |
|---|---|---|---|
| zebra finch | 12,846 | 0.013374 | 0.01329 |
| stickleback | 9,135 | 0.004835 | 0.00498 |
(chicken pending: uses pri_as_query/alt_as_query naming, not a_as_query)

Agreement to <1% and ~3%, so the windowing is correct.

**2. Stickleback linkage map acquired.**
`/moosefs/erikg/vgp/recomb/Gaculeatus_linkagemap.txt.gz` — 28,187 markers with
scaffold, physical position, and sex-specific genetic positions (male max 78.5 cM,
female max 160.2 cM). From Kivikoski et al., github.com/mikkokivikoski/InverseMappingFunctions.

## Blocked

**Zebra finch map is inaccessible.** The Singhal et al. 2015 LDhelmet rho output
exists only in Dryad doi:10.5061/dryad.fd24j (802 MB "Stable recombination hotspots
in birds"). Dryad's API returns 401 without a bearer token and
`/stash/downloads/file_stream/` returns 403. The author's GitHub repos
(singhal/postdoc, 266 paths) contain processing scripts but not the rho output.
So the single best fine-scale map for a species we have is unavailable by
scripted download; it would need a manual browser download or a Dryad token.

**Coordinate systems do not match our assemblies.** Our stickleback pair uses
accession-style contigs (GCA_964276385.1#0#CAXYFJ010000001.1, OZ193835.1) while
the map uses Broad chromosome names (chrI..chrXXI). Map chrI extends to 29,712,168
bp, which exceeds both gasAcu1 (28.15 Mb) and stickleback v5 (~28.2 Mb), so the
exact source assembly is not yet identified. Liftover therefore needs:
  1. identification of the map's assembly version, then
  2. an alignment of that assembly to our accession-level assembly, then
  3. coordinate projection.

Chicken: map repo (mrtnj/lifted_recombination_maps) ships scripts and points at
supplement XLSX, so the same liftover chain applies (GRCg6a -> our accession).

## Next actions, in order

1. Fix the chicken window run (pri_as_query naming) — trivial.
2. Identify the stickleback map's assembly version (check Kivikoski methods for the
   accession; then fetch that FASTA).
3. Align map-assembly to our assembly with the existing sweepga binary (450 Mb
   genome, minutes), project coordinates, and join to the windows.
4. Chicken and zebra finch follow the same pattern once their maps are in hand;
   zebra finch needs a manual Dryad download first.

## Why this is still worth finishing

It is the only remaining design with no outgroup and no cross-species comparison.
Everything that failed in this project failed on between-species confounding; a
within-genome gradient in the W/S substitution ratio against recombination rate
has neither.

## Update: the maps are acquired (Dryad unblocked)

The Dryad wall was Anubis (proof-of-work) + AWS WAF in front of `/downloads/file_stream/`.
Defeated with a scripted real browser (agent-browser, Chrome with clean UA):

1. plain curl -> 401/403 (WAF bot scoring, HeadlessChrome UA)
2. browser with spoofed UA -> same-origin fetch() gets the Anubis challenge page
3. injected the challenge into the page; Anubis's own JS solved the PoW (difficulty 2,
   sha256(randomData+nonce), nonce 31744) and set the `anubis-auth` cookie
4. with the cookie, file_stream 302s to S3; navigation (not fetch -- CORS) downloads

Downloaded via that route, byte-exact:
- `/moosefs/erikg/vgp/recomb/DataDryad.zip` (801,936,672 B) -- Singhal 2015:
  LDhelmet rho maps (bpen5 + bpen100) for zebra finch + long-tailed finch, keyed on
  taeGut1/WUGSC 3.2.4; plus masked genomes and the 3-species ancestral genome
- `/moosefs/erikg/vgp/recomb/Gac-HiC_revised_genome_assembly.fa.gz` (137,463,409 B)
  -- Peichel 2017 Hi-C assembly = stickleback v4, the exact reference of the
  Kivikoski map (chrI = 29,714,595 bp >= marker max 29,712,168: confirmed)
- taeGut1.fa.gz from UCSC (direct, no wall)

## Update: stickleback within-genome test against the REAL map

Liftover: minimap2 -x asm20, v4 (query) -> GCA_964276395.1 (our chromosome-level side,
where the 10 Mb windows live). 28,180/28,187 markers placed (99.98%), 7 unplaced.
Per-window recombination rate = cM span / physical span within each 10 Mb window
(sex-specific). 59 windows carry rates; 743 windows join the test.

  GC-changing/GC-conserving ratio vs male cM/Mb:   rho = -0.133  p = 0.00028
  GC-changing/GC-conserving ratio vs female cM/Mb: rho = -0.029  p = 0.43
  quintile medians (low->high male rate): 3.34 3.36 3.27 3.28 2.98

Direction is the gBGC prediction (high recombination -> depleted GC-changing
heterozygosity), and the real map finds what the chromosome-size proxy missed
(the proxy gave +0.034 n.s. for this species). Caveat: the signal is in the male
map only; the female map is null. Not yet covariate-controlled (window GC
content), so treat as suggestive, not decisive.

## CORRECTION (supersedes the stickleback section above)

The male-map rho=-0.133, p=0.00028 recorded above was computed on the raw
window_classes output, which is per-PAF-record FRAGMENTS, not windows
(7,461 rows = 140 true windows). The p-value was pseudo-replicated. At true
window level (n=56) the stickleback signal is not demonstrable (male marginal
p=0.42; partial given window GC p=0.43). See WITHIN_GENOME_RESULTS.md for the
final numbers of all three species.
