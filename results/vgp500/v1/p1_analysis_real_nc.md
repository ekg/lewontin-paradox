# P1 on the real census axis — pi vs log10(Nc)

Species with actual Nc in the primary set: 255

### ALL classes pooled (n=255)
- power law: slope=+0.0533 (p=8.10e-06), R2=0.076, weight=0.788
- two-segment: breakpoint log10Nc=7.37 (n_low=176 / n_high=79), weight=0.212
  - LOW-Nc segment slope = +0.0419 (p=0.00659)
  - HIGH-Nc segment slope = +0.0926 (p=0.0103) [not flat]

Plateau level (median pi on high-Nc segment) = 0.00695
Floor band = [0.0007, 0.2667]; central = 0.0111
P2 verdict: plateau INSIDE the floor band

### within Aves (n=122)
- power law: slope=+0.0705 (p=3.27e-05), R2=0.134, weight=0.205
- two-segment: breakpoint log10Nc=7.33 (n_low=77 / n_high=45), weight=0.795
  - LOW-Nc segment slope = +0.0375 (p=0.0713)
  - HIGH-Nc segment slope = +0.2156 (p=0.000362) [not flat]

### within Mammalia (n=98)
- power law: slope=+0.0279 (p=9.19e-02), R2=0.029, weight=0.778
- two-segment: breakpoint log10Nc=7.94 (n_low=77 / n_high=21), weight=0.222
  - LOW-Nc segment slope = +0.0145 (p=0.469)
  - HIGH-Nc segment slope = +0.2333 (p=0.18) [FLAT — P1 supported]

### proxy validation: our Nc vs Buffalo et al. (2021) log10Nc

- shared species n=20: Spearman rho(our log10Nc, Buffalo log10Nc) = 0.699 (p=0.000605)
- (these Buffalo values are for the same-species literature estimates, not our own derivations)
