# Phase 4 figures on the corrected (SweepGA-default) backbone

All manuscript figures regenerated from committed scripts on 2026-12-09 by
the parent session (the delegated figure worker was interrupted after
hanging on a recursive grep; the task was executed in-session instead).
Inputs: `analysis_dataset_primary_swdef.tsv` (the primary dataset with
`pi_snv` replaced by the survey-protocol pi: clean-core values for the 106
screen-flagged species, genome-wide otherwise) and
`ne_gccons_swdef.tsv`. MPLBACKEND=Agg used for all matplotlib scripts
(headless box).

## Regenerated figures

| figure | script | notes |
|---|---|---|
| fig01_money_plot | `analysis/vgp500_figures.py` | batch: figs 01–12, all reading the swdef dataset |
| fig13_pi_vs_real_nc | `analysis/vgp500_fig13_nc.py` | n=279; OLS raw slope +0.090 (p=3.4e-18); band relabeled "saturation band" |
| fig15_ne_vs_nc | (earlier this session) | Ne span 1.6 orders vs Nc 11.2 |
| fig16_nc_floor_pileup | `analysis/fig16_nc_pileup.py` (new, committed) | n=113 species with Nc>1e7; **0 above the ceiling band**; the old figure had no committed generator |
| fig17_anchor_panel | `analysis/fig17_three_regime.py` (new, committed) | three-regime schematic rebuilt with ceiling labels; the old figure had no committed generator |
| fig18_nc_plateau | `analysis/vgp500_fig18_plateau.py` | Hill 3-param asymptote 0.0312 (inside the pre-declared band 0.0007–0.267, outside the refined measured band 0.0069–0.0181) |
| fig20_ne_vs_gbgc | `analysis/fig20_ne_vs_gbgc.R` | pooled raw fit **+0.008 (p=0.42, n=428)** — remains null; per-clade slopes updated (fish +0.075 p=0.0049) |

## Key numeric changes vs the pre-correction figures

- fig13: raw OLS +0.053 → **+0.090** (contamination had flattened it)
- fig15: Ne span 3.3 → **1.6 orders** (Nc 11.2)
- fig16: high-census species above the band: some → **none** (max π 0.0170 vs band edge 0.0181)
- fig18: Hill asymptote on corrected data 0.0312
- fig20: pooled +0.010 (p=0.35) → **+0.008 (p=0.42)**

## Manuscript caption/prose numbers now backed by artifacts

- PGLS table: official tree slopes from `pgls/pgls_vgptree_results_swdef.tsv`
- Dated-tree concordance: `/moosefs/erikg/vgp/trees/pgls_results_swdef.tsv`
  (birds +0.095 p=2.0e-10; mammals +0.060 p=0.029; fish +0.082 p=1.1e-4)
- High-census pile: median 0.0056, IQR 0.003–0.008, max 0.0218
  (survey-wide), 0.0170 among Nc>1e7
- Clade medians: Mammalia 0.00314, Aves 0.00415, Actinopterygii 0.00765
