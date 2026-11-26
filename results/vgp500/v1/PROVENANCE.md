# VGP-500 pri/alt heterozygosity — v1 artifacts

Generated 2026-11-26 by the VGP-500 pre-registered survey
(docs/vgp500_preregistration.md). Pipeline: `analysis/vgp500_pi.py` at
commit 8801270 (pair-relative both-direction processing, exact-1:1
enforcement via analysis.vgp_10_pilot.enforce_exact_paf_multiplicity,
cg-cigar pi census, mask_x_run=20).

Source alignments: s3://genomeark/working/staging/all_vs_all_alignments/pri_alt/raw/
(1058 files, ~726 GB, synced 2026-11-26; NOT yet confirmed which aligner run
produced them — dv:f/cg:Z tags are wfmash-style; Shuo to confirm provenance).

- `pi_per_pair_qc.tsv` — 527 pairs, both-direction pi + QC flags
  (ZERO_PI_DUPLICATE_SUSPECT / HIGH_PI_TRIAGE / DIRECTION_DISCREPANCY>20% / SINGLE_DIRECTION)
- `pi_per_species.tsv` — 515 species (10 species have 2 pairs, averaged)
- `analysis_dataset.tsv` — 514 species joined with census proxies
- `master_census_table.tsv` — census proxies (Myhrvold 2015, GBIF, FishBase,
  IUCN via GBIF, exa gap pass; sources per value; LWR model estimates flagged)
- `pair_inventory_species.tsv` — accession -> species resolution
  (NCBI esummary + freeze1 mirror; 16 pairs still partially unresolved)
- `species_roster.txt` — the 514-species roster

Caveats: single-individual pi (no population claims); high-pi outliers
(23 pairs > 2%) need triage review (strain crosses, hybrids, or real high
heterozygosity — e.g. Carcharodon, Mus, Micromys); body masses include
FishBase length-weight model estimates (flagged per row); census Nc is
proxy-based except 32 species with Buffalo et al. 2021 log10Nc.
