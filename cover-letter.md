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

We suggest that the paradox is a pattern with a limit. In a uniform
survey of within-individual heterozygosity from 527 phased assembly
pairs spanning 515 species (509 vertebrates; VGP-500), diversity rises
toward an upper edge at the low-census end, and that edge is
approximately flat above N_c ~ 10^4. We call this upper limit
Lewontin's Plateau. Neutral theory with always-on GC-biased gene
conversion supplies a candidate explanation for it: at GC-changing
sites, mutation--selection--drift balance caps heterozygosity at
mu_(S→W) / (u delta), an N_e-independent gBGC ceiling. The paper
derives this ceiling, machine-checks the algebra in a 19-module Lean 4
library (with the modeling assumptions explicitly imported), and
confronts it with the survey. Forces that suppress diversity -- linked
selection, demography, structure, census error -- move species below
the plateau in the single-site account; they do not set the
theoretical ceiling. The ceiling governs the GC-changing stratum as an
upper bound; whether it governs total pi is part of the open question.

The measured ceiling is 0.0071 at the central parameters (midpoints of
the cited conversion and bias ranges), 0.004 to 0.018 over their full
ranges at mu_(S→W) = 1e-8. The core cap implies u-delta = mu_(S→W) /
cap_ch ~ 7.9e-7, a factor ~1.78 below the measured central 1.40e-6,
with total-pi quantities compared against the f_ch-converted interval
(0.0053–0.0237 at f_ch ~ 0.76). The neutrality deficit -- every
species' distance below the plateau -- is structured: the median
census-bearing screened species realizes ~19% of the limit, the deficit
falls with census size, and the census-tail lanternfish, at ~90%, is
among the closest to neutral. But the GC-changing stratum does not
saturate in the bulk, so the single-site mechanism does not account for
the compression of typical diversity in the sampled range. Repair biases a mismatch, but
inheritance transmits a tract; biased conversion can therefore affect
neighboring GC-conserving variation as well. How far that coupling
extends, and whether it accounts for the height of the plateau, is
the question the survey leaves open.

All analysis code, the machine-checked Lean formalization, and
per-species result tables are archived at
github.com/livingcodeslab/lewontin-paradox with SHA-256 provenance.

We believe this work fits Proc B's scope in evolutionary genetics and
population genomics, and we hope you will consider it.

Sincerely,

Erik Garrison (corresponding author), Shuo Cao, Farnaz Salehi
Department of Genetics, Genomics and Informatics, University of
Tennessee Health Science Center, Memphis, TN, USA
