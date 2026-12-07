# Merge-sweep projection of dense per-interval records (LDhelmet rho) from a
# map reference onto our assembly through a sorted minimap2 PAF.
# Input: single stream sorted by (chr, pos), two record types:
#   A: chr pos A qs qe strand tname ts te ml   (PAF alignment)
#   R: chr pos R mid rho span                   (rho record)
BEGIN { FS = "\t"; OFS = "\t" }
{
    chr = $1; pos = $2 + 0; type = $3
    if (chr != prevchr) { nact = 0; prevchr = chr }
    if (type == "A") {
        na++; AQS[na]=$4+0; AQE[na]=$5+0; AST[na]=$6; ATN[na]=$7; ATS[na]=$8+0; ATE[na]=$9+0; AML[na]=$10+0; ATL[na]=$11+0
        nact++; ACT[nact] = na
        next
    }
    # R: expire alignments that can no longer contain pos
    keep = 0
    for (i = 1; i <= nact; i++) { a = ACT[i]; if (AQE[a] > pos) ACT[++keep] = a }
    nact = keep
    best = 0
    for (i = 1; i <= nact; i++) {
        a = ACT[i]
        if (AQS[a] <= pos && pos < AQE[a] && AML[a] > best) { best = AML[a]; bi = a }
    }
    if (best == 0) { unproj++; next }
    if (AST[bi] == "+") op = ATS[bi] + (pos - AQS[bi]); else op = ATE[bi] - 1 - (pos - AQS[bi])
    if (op < 0 || op >= ATL[bi]) { bad++; next }
    print ATN[bi], op, $5 + 0, $6 + 0
    proj++
}
END { printf "# projected=%d unprojected=%d out_of_target=%d\n", proj, unproj, bad > "/dev/stderr" }
