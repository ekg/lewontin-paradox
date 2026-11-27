# VGP-500 close-out analyses (v1)

## 1. P2 magnitude test — plateau vs 2*mu/(u*delta) band

- observed high-Nc plateau (median pi, small-mass segment) = **0.00730**
- theoretical floor 2*mu/(u*delta): central scenario (mu=1e-8, u_eff=1e-5, delta=0.18) = 0.0111
- scenario grid band = [0.0007, 0.2667] (27 combos: mu in (5e-09, 1e-08, 2e-08), u_eff in (3e-06, 1e-05, 3e-05), delta in (0.05, 0.18, 0.5))
- P2 verdict: plateau is INSIDE the pre-declared floor band

## 2. Within-class segment tests (coarse phylogenetic control)


### within Aves (n=126)
- Spearman rho(log mass, log pi) = -0.417 (p=1.19e-06); power-law slope = -0.1021 (p=5.90e-06)
- two-segment: breakpoint log10(mass)=1.30 (19 small-mass / 107 large-mass)
  - small-mass (high-Nc) slope = +0.3884 (p=0.0414) [not flat]
  - large-mass (low-Nc) slope = -0.1356 (p=2.46e-07) [declining]

### within Mammalia (n=119)
- Spearman rho(log mass, log pi) = -0.066 (p=4.79e-01); power-law slope = -0.0153 (p=2.57e-01)
- two-segment: breakpoint log10(mass)=1.20 (36 small-mass / 83 large-mass)
  - small-mass (high-Nc) slope = +0.1388 (p=0.127) [FLAT]
  - large-mass (low-Nc) slope = -0.0332 (p=0.0526) 

### within fishes (Actinopterygii+Teleostei+chondrichthyans) (n=134)
- Spearman rho(log mass, log pi) = -0.015 (p=8.59e-01); power-law slope = 0.0008 (p=9.55e-01)
- two-segment: breakpoint log10(mass)=1.17 (20 small-mass / 114 large-mass)
  - small-mass (high-Nc) slope = -0.0904 (p=0.355) [FLAT]
  - large-mass (low-Nc) slope = +0.0092 (p=0.572) 

### within reptiles (n=33)
- Spearman rho(log mass, log pi) = -0.756 (p=3.56e-07); power-law slope = -0.1219 (p=2.78e-02)
- two-segment: breakpoint log10(mass)=2.14 (16 small-mass / 17 large-mass)
  - small-mass (high-Nc) slope = -0.4139 (p=0.0185) [not flat]
  - large-mass (low-Nc) slope = +0.0256 (p=0.79) 

### within amphibians (n=17)
- Spearman rho(log mass, log pi) = -0.049 (p=8.52e-01); power-law slope = 0.0017 (p=9.70e-01)
- too few points for a segment fit

## 3. Robustness battery


### primary minus Actinopterygii (n=352)
- Spearman rho(log mass, log pi) = -0.176 (p=9.18e-04); power-law slope = -0.0349 (p=1.26e-03)
- two-segment: breakpoint log10(mass)=1.09 (71 small-mass / 281 large-mass)
  - small-mass (high-Nc) slope = +0.1079 (p=0.226) [FLAT]
  - large-mass (low-Nc) slope = -0.0459 (p=0.000351) [declining]

### primary minus Aves (n=308)
- Spearman rho(log mass, log pi) = -0.090 (p=1.13e-01); power-law slope = -0.0209 (p=5.63e-02)
- two-segment: breakpoint log10(mass)=3.81 (232 small-mass / 76 large-mass)
  - small-mass (high-Nc) slope = -0.0031 (p=0.847) [FLAT]
  - large-mass (low-Nc) slope = -0.0750 (p=0.0458) [declining]

### primary minus Mammalia (n=315)
- Spearman rho(log mass, log pi) = -0.219 (p=8.73e-05); power-law slope = -0.0424 (p=8.68e-04)
- two-segment: breakpoint log10(mass)=3.21 (216 small-mass / 99 large-mass)
  - small-mass (high-Nc) slope = -0.0746 (p=0.000188) [not flat]
  - large-mass (low-Nc) slope = +0.0219 (p=0.506) 

### primary + sensitivity (all species) (n=480)
- Spearman rho(log mass, log pi) = -0.185 (p=4.39e-05); power-law slope = -0.0425 (p=2.11e-05)
- two-segment: breakpoint log10(mass)=0.94 (72 small-mass / 408 large-mass)
  - small-mass (high-Nc) slope = -0.1778 (p=0.0283) [not flat]
  - large-mass (low-Nc) slope = -0.0335 (p=0.00312) [declining]

## 4. Derived Ne = pi/(4*mu) compression (Lewontin ratio, primary data)

| scenario | Ne range | Ne span (log10) | mass span (log10) |
|---|---|---:|---:|
| mu=5e-09 | 550 - 9.83e+05 | 3.25 | 7.68 |
| mu=1e-08 | 275 - 4.92e+05 | 3.25 | 7.68 |
| mu=2e-08 | 138 - 2.46e+05 | 3.25 | 7.68 |

Ne varies ~an order of magnitude less than a mass-proportional census axis would require: the compression is the paradox, measured on primary data.

(Census-size PROXIES remain ordinal; true Nc enters via the Buffalo subset and, later, IUCN-derived estimates.)

