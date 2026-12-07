# Aggregate projected rho records to windows: seq pos rho span -> per-window mean
BEGIN { FS = "\t"; OFS = "\t"; W = win + 0 }
{
    seq = $1; pos = $2 + 0; rho = $3 + 0; span = $4 + 0
    if (span <= 0) span = 1
    w = int(pos / W) * W
    k = seq SUBSEP w
    S[k] += rho * span; T[k] += span; N[k]++
}
END {
    for (k in S) {
        split(k, a, SUBSEP)
        printf "%s\t%d\t%d\t%.6g\t%.0f\n", a[1], a[2], N[k], S[k] / T[k], T[k]
    }
}
