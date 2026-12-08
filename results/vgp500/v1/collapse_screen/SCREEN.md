# Spectrum collapse screen (survey-wide)

Method: the transition fraction (Ts/(Ts+Tv)) of classified within-individual
mismatches, from the per-species aggregate variant-class table (all.tsv, both
directions). 511 species screened.

Diagnosis rule (applied window-wise, 10 Mb windows, >=200 mismatches):
real polymorphism is transition-rich (muroid control Apodemus sylvaticus:
0.60); saturated paralog divergence from collapsed retained haplotigs is
transversion-heavy AND concentrated in high-mismatch-density windows
(window pi up to 0.17 with Ts ~0.40; real het cannot saturate at these rates).

Quarantined species (SPECTRUM_COLLAPSE_QUARANTINE in the sensitivity table):

| species | genome-wide pi | Ts fraction | clean-window pi | collapse share of 1:1-aligned windows |
|---|---|---|---|---|
| Micromys minutus | 0.0576 | 0.413 | 0.0055 | 52% of windows >= 0.02 |
| Mus musculus | 0.0441 | 0.391 | 0.0044 | 84% of aligned bases |
| Ranitomeya imitator | 0.0505 | 0.381 | 0.0110 | high-pi bins Ts 0.39 |
| Heterodontus francisci | 0.0246 | 0.402 | 0.0070 | most windows >= 0.05 |

Clean-window pi values are ordinary for each clade; the genome-wide values are
dominated by the collapsed component. Per-window evidence in
{species}_window_diag.tsv (pi bin, Ts fraction, CpG fraction per window).

Effect on the pile: all four sit above the pre-declared band, so the in-band
count is unchanged (209/510 = 41.0%) and the at/below-ceiling statistic moves
from 94% to 94.5%. Four apparent above-floor exceptions are explained as
assembly artifacts.

Screen is deliberately conservative: low Ts alone does not quarantine
(camel 0.34, fin whale 0.41, bat 0.42 all have normal pi and stay in);
the quarantine requires the pi-by-spectrum interaction.
