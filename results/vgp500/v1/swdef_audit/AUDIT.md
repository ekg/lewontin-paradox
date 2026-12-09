# Alignment-discipline audit: agent filter vs SweepGA configs vs published pi

## Context

The agent-written `enforce_exact_paf_multiplicity` (log-length-ANI greedy
disjointness) was challenged; SweepGA (commit 018e4ce, binary sha 1a544052...,
verified against source) was run over all 1,053 raw wave directions in three
configs: `-n 1:1 -j 0 --scoring ani`, fully default (`-n 1:1`, log-length-ani
scoring, 0.95 overlap, scaffolding on). Census per direction via vc_count
(mask 20).

## Pilot verdicts (forensics documented in session log 2026-12-07/08)

- ani: best on contaminated pairs (mouse 0.044->0.0097) but systematically
  DEFLATES on fragmented raw PAFs (median -26%): with 2.7x-20x redundant raws,
  pure-identity scoring selects the luckiest low-mismatch fragment per region
  (outcome selection). Coelacanth 7x below published (Amemiya 2013 k-mer
  0.0023; Nikaido 2013 individuals 0.0019-0.0024).
- default: closest to agent on clean species; scaffolding costs <=0.4% on pi;
  retains contamination in seg-dup species (mouse 0.034).
- agent: same family as default; retains the most junk (chimp 0.0154 vs
  default 0.0089 vs published 0.0018).
- Raw substrate: some wave PAFs are degenerate (chimp 62.9 Gb aligned for a
  3.1 Gb genome). Eight 2-22.5 GB raws OOM the default config at 32-way
  parallel; reverse directions all present.
- Contamination is ASSEMBLY-intrinsic: passes every 1:1 filter at high
  coverage (chimp 93% coverage, 5x published). Only the windowed pi x Ts
  structure separates it (chimp clean two-thirds ~= published; mouse clean
  windows ~= wild-mouse published).

## Concordance audit (19 species with compiled published pi, Buffalo/Leffler)

median ratio to published: agent 2.19 | default 1.93 | ani 1.59
in [0.7,1.5]x: agent 5 | default 6 | ani 8 of 19
coverage does not predict residual bias (rho -0.19, p 0.44).

Caveat running BOTH ways: some compiled values are from lab/bottlenecked
populations (zebra finch compiled 0.0061 vs wild ~0.013 per Singhal; our
0.0133 matches the wild value). Within-individual wild-caught pi and
population pi from lab lines are different quantities; the audit must not be
read as pure contamination.

## Decisions

- Backbone: SweepGA fully default + `-n 1:1` (the tool's canonical behavior).
- ani table retained as contaminated-pair diagnostic only.
- Species-level QC: windowed pi x Ts screen over all species (clean-core pi);
  quarantine or clean-core reporting for species whose genome-wide pi is
  carried by spectrally saturated windows.
- The old agent-filter table is retained as the sensitivity column.
