# GC-controlled partial correlations, stickleback within-genome recombination test

Method: 10 Mb windows; substitution-class counts from the window_classes raw
output aggregated (summed) per (seq, win_start) as the tool specifies; joined to
sex-specific cM/Mb rates from the Kivikoski/Peichel-v4 map lifted onto
GCA_964276395.1, and to streaming windowed GC content of the same assembly
(seq, win_start, gc, at, gcfrac; ACGT only, case-insensitive, no padding past
sequence ends); filters: aligned>20000, (AT+CG)>100, cpg/(six classes)<0.20,
n>=5, pspan>1e6; ratio = (AG+CT+AC+GT)/(AT+CG); Spearman throughout; partial
Spearman = rank-residual method (rank all three variables, regress
rank(ratio) and rank(map rate) on rank(gcfrac), Pearson-correlate the two
residual vectors; p from t with n-3 df). R base only.

## Join and filters

- raw window_classes rows in /tmp/stick10_win.tsv: 7461 -> 140 unique
  (seq, win_start) windows after aggregation (the file is one line per
  PAF-record/window split; aggregation is the tool's documented downstream
  step)
- windows with map rates (gacu_window_rates.tsv): 59
- joined (seq, win_start): 59
- dropped by filters: 1 by (AT+CG)<=100, 1 by n<5, 2 by pspan<=1e6 (one window
  failed two criteria)
- **n after filters: 56**

## Marginal Spearman correlations

| comparison | rho | p |
|---|---|---|
| ratio vs gcfrac | -0.2519 | 0.0610 |
| male cM/Mb vs gcfrac | +0.7242 | 2.83e-10 |
| ratio vs male cM/Mb | -0.1106 | 0.4170 |
| ratio vs female cM/Mb | -0.0104 | 0.9394 |

## Partial Spearman (rank-residual method), controlling gcfrac

| comparison | partial rho | p (t, n-3 df) |
|---|---|---|
| ratio vs male cM/Mb &#124; gcfrac | +0.1076 | 0.4342 |
| ratio vs female cM/Mb &#124; gcfrac | +0.0829 | 0.5475 |

## Within-contig check (ratio vs male cM/Mb, per contig)

- contigs tested (>=3 windows): 12
- median per-contig Spearman rho: **-0.25**
- contigs with p<0.05: **0** (exact permutation p-values; smallest is
  OZ193833.1, n=4 windows, rho=-1.0, p=0.0833)

| contig | windows | rho | p |
|---|---|---|---|
| OZ193833.1 | 4 | -1.000 | 0.0833 |
| OZ193843.1 | 3 | -1.000 | 0.3333 |
| OZ193845.1 | 3 | -1.000 | 0.3333 |
| OZ193835.1 | 3 | -0.500 | 1.0000 |
| OZ193837.1 | 3 | -0.500 | 1.0000 |
| OZ193841.1 | 3 | -0.500 | 1.0000 |
| OZ193834.1 | 4 | 0.000 | 1.0000 |
| OZ193836.1 | 3 | +0.500 | 1.0000 |
| OZ193838.1 | 3 | +0.500 | 1.0000 |
| OZ193839.1 | 3 | +0.500 | 1.0000 |
| OZ193840.1 | 3 | +0.500 | 1.0000 |
| OZ193842.1 | 3 | +0.500 | 1.0000 |

## Interpretation

GC content is a strong positive correlate of male recombination rate
(rho=+0.72) and a marginally negative correlate of the W/S ratio
(rho=-0.25, p=0.061), as expected if GC content partially reflects historical
gBGC. After removing the GC linear-rank component, the negative ratio-vs-male
association disappears entirely (partial rho=+0.11, p=0.43), and the female-map
association is equally null. In this filtered, per-window-aggregated join
(n=56) even the marginal ratio-vs-male correlation is not significant
(rho=-0.11, p=0.42), and no single contig shows a significant within-contig
association. This is more conservative than the earlier PROGRESS.md preliminary
(rho=-0.133, p=0.00028), which predated per-window aggregation of the raw
window_classes rows and the GC covariate; with the documented aggregation and
the specified filters, the stickleback within-genome gBGC signal does not
survive.

## Data files (this directory)

- `stick_window_gc2.tsv` -- GCA_964276395.1, 170 windows (all assembly
  sequences; seq, win_start, gc_count, at_count, gcfrac)
- `zf_window_gc.tsv` -- GCA_048772025.1 (zebra finch alt assembly), 121
  windows; window set identical to the 121 unique (seq, win_start) in
  /tmp/zf10_win.tsv

Analysis script: /moosefs/erikg/vgp/recomb/gc_partials.R
