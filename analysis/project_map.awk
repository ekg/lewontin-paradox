# Project linkage-map markers from a reference assembly onto our assembly
# through a minimap2 PAF (query = map reference, target = our assembly),
# then aggregate to recombination rate per window.
#
# input 1: minimap2 PAF (map-ref -> ours)
# input 2: markers TSV: scaffold  pos  chr  male_cM  female_cM
# input 3: window size (bp)
# output: per-window marker and rate table:
#   our_seq  win_start  n_markers  male_cM_span  female_cM_span  our_pos_span  male_cMMb  female_cMMb
BEGIN {
    FS = "\t"; OFS = "\t"; W = win ? win : 10000000
    # pass -v win=10000000
    nr = 0
}
# ---- load PAF alignments (field 1=qseq, 3=qlen, 8=qs, 9=qe, 12=strand, 6=tseq, 8.. ; PAF: q qsize qs qe strand t tsize ts te ...) -- careful: standard PAF:
# 1 qname 2 qlen 3 qs 4 qe 5 strand 6 tname 7 tlen 8 ts 9 te 10 mlen 11 blen 12 mapq ...
NR==FNR && /^[^#]/ {
    qn = $1; ql = $2; qs = $3; qe = $4; st = $5; tn = $6; ts = $8; te = $9; ml = $10; bl = $11
    # keep the highest-identity-longest alignment per query interval start
    score = ml - (bl - ml)
    k = qn SUBSEP qs SUBSEP qe
    if (!(k in seen) || score > seen[k]) { seen[k] = score; n++ }
    QN[n] = qn; QS[n] = qs; QE[n] = qe; ST[n] = st; TN[n] = tn; TS[n] = ts; TE[n] = te; ML[n] = ml; BL[n] = bl
    if (qn in FIRST) { IDX[qn] = IDX[qn] SUBSEP n } else { FIRST[qn] = 1; IDX[qn] = n }
    next
}
# ---- markers
{
    scaf = $1; pos = $2 + 0; mc = $4 + 0; fc = $5 + 0
    if (!(scaf in IDX)) { unplaced++; next }
    best = 0
    cnt = split(IDX[scaf], ii, SUBSEP)
    for (j = 1; j <= cnt; j++) {
        i = ii[j]
        if (pos < QS[i] || pos >= QE[i]) continue
        if (ML[i] > best) { best = ML[i]; bi = i }
    }
    if (best == 0) { unplaced++; next }
    i = bi
    if (ST[i] == "+") op = TS[i] + (pos - QS[i]); else op = TE[i] - 1 - (pos - QS[i])
    seq = TN[i]; w = int(op / W) * W
    key = seq SUBSEP w
    N[key]++
    if (!(key in MINPOS) || op < MINPOS[key]) MINPOS[key] = op
    if (!(key in MAXPOS) || op > MAXPOS[key]) MAXPOS[key] = op
    if (!(key in MINMC) || mc < MINMC[key]) MINMC[key] = mc
    if (!(key in MAXMC) || mc > MAXMC[key]) MAXMC[key] = mc
    if (!(key in MINFC) || fc < MINFC[key]) MINFC[key] = fc
    if (!(key in MAXFC) || fc > MAXFC[key]) MAXFC[key] = fc
    placed++
}
END {
    for (key in N) {
        split(key, a, SUBSEP); seq = a[1]; w = a[2]
        pspan = MAXPOS[key] - MINPOS[key]
        mspan = MAXMC[key] - MINMC[key]
        fspan = MAXFC[key] - MINFC[key]
        printf "%s\t%d\t%d\t%.4f\t%.4f\t%d\t%.5f\t%.5f\n", seq, w, N[key], mspan, fspan, pspan, (pspan > 0 ? mspan / (pspan / 1e6) : 0), (pspan > 0 ? fspan / (pspan / 1e6) : 0)
    }
    printf "# placed=%d unplaced=%d\n", placed, unplaced > "/dev/stderr"
}
