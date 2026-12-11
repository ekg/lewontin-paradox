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
is not a mystery to be explained away — it is the expectation of
neutral theory once always-on GC-biased gene conversion is included.
The standard mutation–selection–drift balance at W/S sites under gBGC
saturates to a diversity ceiling $2 mu_(S arrow W) \/ (u delta)$, at the
level the measured parameters give (~0.01). The paper derives this
ceiling, machine-checks it in a 17-module Lean 4 library, and
confronts it with a uniform within-individual survey of 527 phased
assembly pairs spanning 515 species (509 vertebrates; VGP-500) — one
pipeline, one alignment modality, nothing excluded.

The survey measures the plateau directly on actual census sizes: the
upper envelope of diversity is flat across nine orders of census size
and sits at the predicted height. The limit, pre-declared to exclude
zero census-bearing species of the screened set, is L ~ 0.0165 on core
strata; the fitted cap implies u-delta ~ 1.6e-6 at mu = 1e-8, within
12% of the measured-parameter central value. The bound binds as a sum
of two caps — the GC-changing stratum of every top-diversity species
pinned at the cap regardless of census size or clade, the
GC-conserving stratum carrying the variation — and the neutrality
deficit (every species' distance below the plateau) is structured: it
falls with census size, and the census-tail lanternfish is among the
closest to neutral. Who sets the class-blind cap is the open question
the survey frames.

All analysis code, the machine-checked Lean formalization, and
per-species result tables are archived at
github.com/livingcodeslab/lewontin-paradox with SHA-256 provenance.

We believe this work fits Proc B's scope in evolutionary genetics and
population genomics, and we hope you will consider it.

Sincerely,

Erik Garrison (corresponding author), Shuo Cao, Farnaz Salehi
Department of Genetics, Genomics and Informatics, University of
Tennessee Health Science Center, Memphis, TN, USA
