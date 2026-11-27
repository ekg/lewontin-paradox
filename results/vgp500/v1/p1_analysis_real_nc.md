# P1 on the real census axis — pi vs log10(Nc)

Species with actual Nc in the primary set: 200

### ALL classes pooled (n=200)
- power law: slope=+0.0538 (p=3.47e-07), R2=0.123, weight=0.539
- two-segment: breakpoint log10Nc=6.87 (n_low=128 / n_high=72), weight=0.461
  - LOW-Nc segment slope = +0.0335 (p=0.0241)
  - HIGH-Nc segment slope = +0.0997 (p=0.000181) [not flat]

Plateau level (median pi on high-Nc segment) = 0.00692
Floor band = [0.0007, 0.2667]; central = 0.0111
P2 verdict: plateau INSIDE the floor band

### within Aves (n=123)
- power law: slope=+0.0695 (p=1.60e-05), R2=0.143, weight=0.205
- two-segment: breakpoint log10Nc=7.33 (n_low=79 / n_high=44), weight=0.795
  - LOW-Nc segment slope = +0.0397 (p=0.0402)
  - HIGH-Nc segment slope = +0.2143 (p=0.000361) [not flat]

### within Mammalia (n=52)
- power law: slope=+0.0132 (p=6.52e-01), R2=0.004, weight=0.852
- two-segment: breakpoint log10Nc=5.81 (n_low=38 / n_high=14), weight=0.148
  - LOW-Nc segment slope = -0.0063 (p=0.88)
  - HIGH-Nc segment slope = +0.0606 (p=0.435) [FLAT — P1 supported]

### proxy validation: our Nc vs Buffalo et al. (2021) log10Nc

- shared species n=14: Spearman rho(our log10Nc, Buffalo log10Nc) = 0.806 (p=0.000497)
- (these Buffalo values are for the same-species literature estimates, not our own derivations)
