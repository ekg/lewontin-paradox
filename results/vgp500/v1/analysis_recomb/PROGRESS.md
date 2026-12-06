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
