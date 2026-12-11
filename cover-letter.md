# Cover letter — Proceedings of the Royal Society B

Dear Editors,

We are pleased to submit "Lewontin's Plateau" for consideration as a
research article in *Proceedings of the Royal Society B*.

Lewontin's paradox of variation — neutral nucleotide diversity varying
by only about two orders of magnitude across metazoans whose census
sizes span seven — has stood for fifty years as a central tension in
population genetics. The leading proposed resolutions have been shown
quantitatively insufficient: linked selection cannot flatten the
relationship (Buffalo 2021), and weak genetic draft gives a sub-linear
but not flat scaling (Achaz & Schertzer 2023). Charlesworth & Jensen
(2022) catalog the candidate forces and conclude that none is
sufficient.

This paper resolves the framing rather than the forces: the flattening
is not a mystery to be explained away — neutral theory with always-on
GC-biased gene conversion predicts a W/S-stratum ceiling
$mu_(S arrow W) \/ (u delta)$: 0.0071 at the measured central
parameters (midpoints of the cited conversion and bias ranges), 0.004
to 0.018 over their full ranges at $mu_(S arrow W) = 10^(-8)$. The
paper derives this ceiling, machine-checks the algebra in a 19-module
Lean 4 library (with the modeling assumptions explicitly imported),
and confronts it with a uniform within-individual heterozygosity survey
of 527 phased assembly pairs spanning 515 species (509 vertebrates;
VGP-500) — one pipeline, one alignment modality, nothing silently
excluded.

The survey measures the plateau directly on actual census sizes:
per-bin maxima above $N_c ~ 10^4$ are approximately flat while the q90
envelope rises. The limit, L ~ 0.0165 on core strata, is the
census-bearing sample maximum plus a margin; 2 of 354 screened
vertebrates exceed it (0.56%, both census-less). Both strata are
elevated at the frontier; the GC-changing stratum does not saturate in
the bulk, so the stratified test rejects the single-site mechanism and
the tract-coupled rescue is a hypothesis. The core cap implies
u-delta = μ_S→W / cap_ch ~ 7.9e-7 at μ = 1e-8, a factor ~1.78 below
the measured central 1.40e-6, with the total-pi quantities compared
against the f_ch-converted interval (0.0053–0.0237 at f_ch ~ 0.76).
The neutrality deficit (every species' distance below the plateau) is
structured: the median census-bearing screened species realizes ~19%
of the limit, it falls with census size, and the census-tail
lanternfish, at ~90%, is among the closest to neutral. Whether a
transmission bias whose direction is set by GC-changing mismatches can
shorten genealogies across enough surrounding sequence to account for
the compression in both classes is the open question the survey
frames.

All analysis code, the machine-checked Lean formalization, and
per-species result tables are archived at
github.com/livingcodeslab/lewontin-paradox with SHA-256 provenance.

We believe this work fits Proc B's scope in evolutionary genetics and
population genomics, and we hope you will consider it.

Sincerely,

Erik Garrison (corresponding author), Shuo Cao, Farnaz Salehi
Department of Genetics, Genomics and Informatics, University of
Tennessee Health Science Center, Memphis, TN, USA
