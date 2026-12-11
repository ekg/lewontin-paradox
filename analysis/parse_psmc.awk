# Parse a PSMC .psmc into a Ne(t) table.
#   TR <theta> <rho>;  RS <k> <t[k]> <lambda[k]> ...
#   Ne(k) = lambda[k]*theta/(4*mu);  time = t[k]*2*N0*gen years,  N0 = theta/(4*mu)
# usage: awk -v mu= -v gen= -v label= -f parse_psmc.awk f.psmc
BEGIN { FS = "\t"; print "label\tinterval\tyears_before_present\tNe\ttheta\tmu\tgen_years" }
$1 == "TR" { theta = $2 + 0 }
$1 == "RS" { n++; k[n] = $2 + 0; t[n] = $3 + 0; lam[n] = $4 + 0 }
END {
  if (n == 0 || theta <= 0) exit 1
  N0 = theta / (4 * mu)
  maxk = -1
  for (i = 1; i <= n; i++) if (k[i] > maxk) maxk = k[i]
  start = n - (maxk + 1) + 1          # last EM iteration only
  for (i = start; i <= n; i++)
    printf "%s\t%d\t%.2f\t%.2f\t%.9f\t%.3g\t%.4g\n", label, k[i], t[i] * 2 * N0 * gen, lam[i] * N0, theta, mu, gen
}
