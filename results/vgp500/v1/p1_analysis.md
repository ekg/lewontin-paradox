# VGP-500 P1 analysis — pi saturation (v1)

## Primary set: 434 species (triage-passing, mass available)

| model | AIC | delta AIC | weight |
|---|---:|---:|---:|
| power_law | -1082.9 | 0.0 | 0.711 |
| two_segment | -1081.1 | 1.8 | 0.285 |
| linear_raw | -1073.0 | 10.0 | 0.005 |

Single power law: slope=-0.0308 (p=1.44e-03), R2=0.023
Two-segment fit: breakpoint at log10(mass_g)=1.24 (91 species below / 343 above)
- small-mass (high-Nc) segment slope = 0.0603 (SE 0.0629, p=0.338) -> indistinguishable from zero (P1 supported)
- large-mass (low-Nc) segment slope = -0.0409 (SE 0.0118, p=0.000603)
- plateau level (geometric mean pi on small-mass segment) = 0.00586

## Robustness (all species incl. triage sensitivity set): n=480
| model | AIC | delta AIC | weight |
|---|---:|---:|---:|
| power_law | -1097.5 | 0.0 | 0.638 |
| two_segment | -1096.3 | 1.1 | 0.362 |
| linear_raw | -1079.4 | 18.0 | 0.000 |
- small-mass slope = -0.1778 (p=0.0283); large-mass slope = -0.0335 (p=0.00312)

## Per-class descriptives (primary set)

| class | n | median pi_snv | median mass g |
|---|---:|---:|---:|
| Aves | 126 | 0.00647 | 496 |
| Mammalia | 120 | 0.00538 | 109 |
| Actinopterygii | 83 | 0.00818 | 426 |
| Teleostei | 44 | 0.00756 | 1000 |
| Reptilia | 39 | 0.00512 | 161 |
| Amphibia | 24 | 0.01211 | 27 |
| Elasmobranchii | 12 | 0.01171 | 11400 |
| Ascidiacea | 4 | 0.01856 | 2 |
| Squamata | 2 | 0.00704 | nan |
| NA | 1 | 0.00469 | nan |
| Chondrostei | 1 | 0.00891 | 16000 |
| Holostei | 1 | 0.00373 | 9300 |
| Asteroidea | 1 | 0.00813 | 52 |
| Testudines | 1 | 0.00757 | nan |
| Holocephali | 1 | 0.00644 | 1350 |
| Petromyzonti | 1 | 0.01398 | 150 |
| Myxini | 1 | 0.01880 | 80 |
| Actinopteri | 1 | 0.00456 | nan |

## Direct Nc subset (Buffalo et al. 2021 log10 Nc)

n=31: slope log10(pi)~log10(Nc) = 0.0469 (SE 0.0352, p=0.1933), R2=0.058
(subset too small for its own breakpoint fit; reported descriptively)


**Caveats (pre-registered):** raw analysis, no PGLS yet (needs a dated
vertebrate tree); body mass is an inverse Nc proxy treated ordinally in
robustness checks; single-individual pi; see triage_verdicts.tsv for
per-pair exclusions and PROVENANCE.md for pipeline details.

