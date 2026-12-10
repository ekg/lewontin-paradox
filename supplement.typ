// Supplementary material for "Lewontin's Plateau"
// Compile: typst compile supplement.typ
// All figures generated from the committed scripts (see Methods for paths);
// inputs ship in-repo.

#set page(paper: "us-letter", margin: (x: 1.1in, y: 1.05in))
#set text(font: "New Computer Modern", size: 11pt)

#align(center)[
  #text(size: 16pt, weight: "bold")[Supplementary material]
  #text(size: 11pt)[Garrison, Cao, Salehi — _Lewontin's Plateau_]
]

= Supplementary figures

#figure(
  image("results/vgp500/v1/figs/fig02_direct_nc_and_tier1.png", width: 100%),
  caption: [Direct census-size axis alongside the Tier-1 compiled data.],
)

#figure(
  image("results/vgp500/v1/figs/fig03_pi_spectrum.png", width: 100%),
  caption: [The $pi$ spectrum across the survey.],
)

#figure(
  image("results/vgp500/v1/figs/fig04_class_violins.png", width: 100%),
  caption: [Substitution-class distributions by clade.],
)

#figure(
  image("results/vgp500/v1/figs/fig05_within_class.png", width: 100%),
  caption: [Within-class diversity comparisons.],
)

#figure(
  image("results/vgp500/v1/figs/fig06_iucn_pi.png", width: 100%),
  caption: [$pi$ by IUCN category.],
)

#figure(
  image("results/vgp500/v1/figs/fig07_ne_compression.png", width: 100%),
  caption: [Mass-axis $N_e$ compression: derived $N_e$ vs census proxies.],
)

#figure(
  image("results/vgp500/v1/figs/fig08_direction_consistency.png", width: 100%),
  caption: [Forward/reverse direction consistency per pair (QC; median 1.2%).],
)

#figure(
  image("results/vgp500/v1/figs/fig09_collapse_rate.png", width: 100%),
  caption: [Assembly collapse rates across the survey.],
)

#figure(
  image("results/vgp500/v1/figs/fig10_order_bubbles.png", width: 100%),
  caption: [Order-level $pi$ bubbles across the vertebrate tree.],
)

#figure(
  image("results/vgp500/v1/figs/fig11_floor_pileup.png", width: 100%),
  caption: [Genome-wide $pi$ pile-up against the ceiling band (all species).],
)

#figure(
  image("results/vgp500/v1/figs/fig12_sensitivity_overlay.png", width: 100%),
  caption: [Sensitivity overlay: primary vs sensitivity-set $pi$ distributions.],
)

#figure(
  image("results/vgp500/v1/figs/fig15_ne_vs_nc.png", width: 90%),
  caption: [Derived $N_e = pi slash (4 mu)$ vs compiled $N_c$ (the\ndashed line is $N_e = N_c$). Removed from the main text as a re-plot\nof the main-text census-axis figure; retained here for the record.],
)

#figure(
  image("results/vgp500/v1/figs/fig18_nc_plateau.png", width: 100%),
  caption: [Hill 3-parameter fit: observed plateau vs the pre-declared and\nmeasured-parameter bands (the asymptote sits inside the wide band and\noutside the refined band).],
)

#figure(
  image("results/vgp500/v1/fig19_contrast_diagnostics.png", width: 100%),
  caption: [Contrast-level diagnostics for the intensity regression on the\ncensus-size axis: contrast distribution, leave-one-out stability, and\nclade slopes.],
)
