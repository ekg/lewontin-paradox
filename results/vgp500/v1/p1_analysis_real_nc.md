# P1 on the real census axis — pi vs log10(Nc)

Species with actual Nc in the primary set: 279

### ALL classes pooled (n=279)
- power law: slope=+0.0590 (p=4.49e-08), R2=0.103, weight=0.676
- two-segment: breakpoint log10Nc=7.37 (n_low=188 / n_high=91), weight=0.324
  - LOW-Nc segment slope = +0.0433 (p=0.00293)
  - HIGH-Nc segment slope = +0.0991 (p=0.000377) [not flat]

Plateau level (median pi on high-Nc segment) = 0.00730
Floor band = [0.0007, 0.2667]; central = 0.0111
P2 verdict: plateau INSIDE the floor band

### within Aves (n=122)
- power law: slope=+0.0705 (p=3.27e-05), R2=0.134, weight=0.205
- two-segment: breakpoint log10Nc=7.33 (n_low=77 / n_high=45), weight=0.795
  - LOW-Nc segment slope = +0.0375 (p=0.0713)
  - HIGH-Nc segment slope = +0.2156 (p=0.000362) [not flat]

### within Mammalia (n=102)
- power law: slope=+0.0234 (p=1.49e-01), R2=0.021, weight=0.732
- two-segment: breakpoint log10Nc=7.93 (n_low=80 / n_high=22), weight=0.268
  - LOW-Nc segment slope = +0.0084 (p=0.67)
  - HIGH-Nc segment slope = +0.2567 (p=0.133) [FLAT — P1 supported]

### proxy validation: our Nc vs Buffalo et al. (2021) log10Nc

- shared species n=27: Spearman rho(our log10Nc, Buffalo log10Nc) = 0.596 (p=0.00103)
- (these Buffalo values are for the same-species literature estimates, not our own derivations)
