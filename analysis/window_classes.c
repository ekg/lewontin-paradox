/* window_classes.c -- per-window substitution-class counts from a pri/alt 1:1 PAF.
 *
 * The within-genome recombination test needs heterozygosity by site class in
 * genomic windows, joined to a recombination map. All existing output is
 * per-species aggregate, so this emits one line per (sequence, window) with the
 * six unordered substitution classes plus CpG-context counts.
 *
 * Output (TSV, unsorted; aggregate with sort/awk):
 *   seq  win_start  win_end  aligned  AT  CG  AG  CT  AC  GT  cpg  cpg_AT  cpg_CG
 *
 * AT and CG are the GC-class-conserving transversions -- the class gBGC cannot
 * act on -- so the ratio of classes within a window is the within-genome signal.
 *
 * Records are processed in file order and each is split at window boundaries, so
 * no in-memory map is needed; sort/aggregate downstream.
 *
 * usage: window_classes <paf[.gz]> <query.fa> <target.fa> <window_bases> <out.tsv>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <htslib/faidx.h>
#include <htslib/bgzf.h>
#include <htslib/hts.h>

static inline char up(char c) { return (c >= 'a' && c <= 'z') ? (char)(c - 32) : c; }

enum { C_AC = 0, C_AG, C_AT, C_CG, C_CT, C_GT };

static int pair_idx(char a, char b) {
    a = up(a); b = up(b);
    char x = a < b ? a : b, y = a < b ? b : a;
    if (x=='A'&&y=='C') return C_AC;
    if (x=='A'&&y=='G') return C_AG;
    if (x=='A'&&y=='T') return C_AT;
    if (x=='C'&&y=='G') return C_CG;
    if (x=='C'&&y=='T') return C_CT;
    if (x=='G'&&y=='T') return C_GT;
    return -1;
}

static void revcomp(char *s, int64_t n) {
    for (int64_t i = 0, j = n - 1; i <= j; i++, j--) { char t = s[i]; s[i] = s[j]; s[j] = t; }
    for (int64_t i = 0; i < n; i++) {
        switch (s[i]) {
            case 'A': s[i]='T'; break; case 'C': s[i]='G'; break;
            case 'G': s[i]='C'; break; case 'T': s[i]='A'; break;
            case 'a': s[i]='T'; break; case 'c': s[i]='G'; break;
            case 'g': s[i]='C'; break; case 't': s[i]='A'; break;
            default: break;
        }
    }
}

static const char *resolve_name(faidx_t *fai, const char *nm, char *buf, size_t bufsz) {
    if (faidx_seq_len64(fai, nm) >= 0) return nm;
    const char *h = strrchr(nm, '#');
    if (h && h[1]) { snprintf(buf, bufsz, "%s", h + 1); if (faidx_seq_len64(fai, buf) >= 0) return buf; }
    return NULL;
}

typedef struct { int64_t aligned, n[6], cpg, cpg_n[6]; } acc_t;

static void flush_win(FILE *out, const char *seq, int64_t ws, int64_t we, acc_t *a) {
    if (a->aligned == 0 && a->n[0]+a->n[1]+a->n[2]+a->n[3]+a->n[4]+a->n[5] == 0) return;
    fprintf(out, "%s\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\n",
        seq, (long)ws, (long)we, (long)a->aligned,
        (long)a->n[C_AT], (long)a->n[C_CG], (long)a->n[C_AG], (long)a->n[C_CT],
        (long)a->n[C_AC], (long)a->n[C_GT], (long)a->cpg,
        (long)a->cpg_n[C_AT], (long)a->cpg_n[C_CG]);
    memset(a, 0, sizeof *a);
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "usage: %s <paf[.gz]> <query.fa> <target.fa> <window_bases> <out.tsv>\n", argv[0]);
        return 2;
    }
    const char *paf_path = argv[1], *q_path = argv[2], *t_path = argv[3];
    int64_t W = atoll(argv[4]); if (W <= 0) W = 1000000;
    FILE *out = fopen(argv[5], "w");
    if (!out) { fprintf(stderr, "cannot write %s\n", argv[5]); return 1; }

    faidx_t *qfai = fai_load3(q_path, NULL, NULL, FAI_CREATE);
    faidx_t *tfai = fai_load3(t_path, NULL, NULL, FAI_CREATE);
    if (!qfai || !tfai) { fprintf(stderr, "faidx load failed\n"); return 1; }
    BGZF *fp = bgzf_open(paf_path, "r");
    if (!fp) { fprintf(stderr, "cannot open %s\n", paf_path); return 1; }

    kstring_t line = {0,0,NULL};
    acc_t acc; memset(&acc, 0, sizeof acc);
    char *cur_seq = NULL;
    int64_t cur_win = -1;
    long records = 0, skipped = 0;

    while (bgzf_getline(fp, '\n', &line) >= 0) {
        if (line.l == 0 || line.s[0] == '#') continue;
        char *f[64]; int nf = 0; char *p = line.s;
        while (nf < 64 && p && *p) {
            f[nf++] = p;
            char *tab = strchr(p, '\t');
            if (tab) { *tab = '\0'; p = tab + 1; } else break;
        }
        if (nf < 12) continue;
        char *cigar = NULL;
        for (int i = 12; i < nf; i++) if (strncmp(f[i], "cg:Z:", 5) == 0) { cigar = f[i] + 5; break; }
        if (!cigar) continue;

        char qbuf[256], tbuf[256];
        const char *qn = resolve_name(qfai, f[0], qbuf, sizeof qbuf);
        const char *tn = resolve_name(tfai, f[5], tbuf, sizeof tbuf);
        if (!qn || !tn) { skipped++; continue; }

        int64_t qs = atoll(f[2]), qe = atoll(f[3]), ts = atoll(f[7]), te = atoll(f[8]);
        int rev = (f[4][0] == '-');
        int64_t qgot = 0, tgot = 0;
        char *qseq = faidx_fetch_seq64(qfai, qn, qs, qe - 1, &qgot);
        char *tseq = faidx_fetch_seq64(tfai, tn, ts, te - 1, &tgot);
        if (!qseq || !tseq) { free(qseq); free(tseq); skipped++; continue; }
        if (rev) revcomp(qseq, qgot);
        records++;

        int64_t qi = 0, ti = 0;
        char *cp = cigar;
        while (*cp) {
            char *endp = NULL;
            long long len = strtoll(cp, &endp, 10);
            if (endp == cp) { cp++; continue; }
            char op = *endp; if (!op) break; cp = endp + 1;
            if (op == '=' || op == 'X') {
                for (int64_t k = 0; k < len; k++) {
                    int64_t abs_pos = ts + ti + k;
                    int64_t win = abs_pos / W;
                    /* switch window (or sequence) -> flush */
                    if (!cur_seq || strcmp(cur_seq, tn) != 0 || win != cur_win) {
                        if (cur_seq) flush_win(out, cur_seq, cur_win * W, (cur_win + 1) * W, &acc);
                        free(cur_seq); cur_seq = strdup(tn);
                        cur_win = win;
                    }
                    acc.aligned++;
                    if (qi + k < qgot && ti + k < tgot) {
                        char a = up(tseq[ti + k]), b = up(qseq[qi + k]);
                        if (a != b) {
                            int idx = pair_idx(a, b);
                            if (idx >= 0) {
                                acc.n[idx]++;
                                /* CpG on the target/reference strand */
                                char l = (ti + k > 0) ? up(tseq[ti + k - 1]) : 0;
                                char r = (ti + k + 1 < tgot) ? up(tseq[ti + k + 1]) : 0;
                                if ((a == 'C' && r == 'G') || (a == 'G' && l == 'C')) {
                                    acc.cpg++; acc.cpg_n[idx]++;
                                }
                            }
                        }
                    }
                }
                qi += len; ti += len;
            } else if (op == 'I') { qi += len; }
            else if (op == 'D') {
                for (int64_t k = 0; k < len; k++) {
                    int64_t abs_pos = ts + ti + k;
                    int64_t win = abs_pos / W;
                    if (!cur_seq || strcmp(cur_seq, tn) != 0 || win != cur_win) {
                        if (cur_seq) flush_win(out, cur_seq, cur_win * W, (cur_win + 1) * W, &acc);
                        free(cur_seq); cur_seq = strdup(tn);
                        cur_win = win;
                    }
                    acc.aligned++;
                }
                ti += len;
            }
        }
        free(qseq); free(tseq);
    }
    if (cur_seq) flush_win(out, cur_seq, cur_win * W, (cur_win + 1) * W, &acc);
    free(cur_seq); free(line.s);
    bgzf_close(fp); fclose(out);
    fai_destroy(qfai); fai_destroy(tfai);
    fprintf(stderr, "records=%ld skipped=%ld window=%ld\n", records, skipped, (long)W);
    return 0;
}
