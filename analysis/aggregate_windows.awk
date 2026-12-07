# Aggregate per-PAF-record window fragments (window_classes output) to true
# windows: sum all count columns per (seq, window start).
# in:  seq start end aligned AT CG AG CT AC GT cpg cpgAT cpgCG
# out: same 13-column schema, one row per unique (seq,start)
BEGIN { FS = "\t"; OFS = "\t" }
{
    k = $1 SUBSEP $2
    if (!(k in seen)) { seen[k] = 1; S[k] = $1; W[k] = $2; E[k] = $3 }
    if ($3 + 0 > E[k]) E[k] = $3 + 0
    for (i = 4; i <= 13; i++) A[k, i] += $i
}
END {
    for (k in seen) {
        line = S[k] OFS W[k] OFS E[k]
        for (i = 4; i <= 13; i++) line = line OFS A[k, i]
        print line
    }
}
