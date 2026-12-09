#!/usr/bin/env bash
# One direction: census one sw11-filtered PAF. Args: <paf path> <out rows dir>
set -u
f="$1"; ROWS="$2"
VCC=/moosefs/erikg/lewontin-paradox/bin/vc_count
b=$(basename "$f" .paf)
q=${b%%_vs_*}; t=${b##*_vs_}
fa() { for p in /moosefs/erikg/vgp/pri_alt/asm_alt/$1.fna.gz /moosefs/erikg/vgp/pri_alt/asm_ncbi/$1.fna.gz /moosefs/erikg/vgp/pri_alt/asm_ncbi/$1.genomic.fna.gz /moosefs/erikg/vgp/pri_alt/asm_ncbi/$1.genomic.fna /moosefs/erikg/vgp/pri_alt/asm_alt/$1.fna; do [ -f "$p" ] && { printf '%s' "$p"; return; }; done; }
qf=$(fa "$q"); tf=$(fa "$t")
if [ -z "$qf" ] || [ -z "$tf" ]; then printf 'MISSING_FASTA\t%s\n' "$b" >> "${ROWS}/_missing.tsv"; exit 0; fi
stats=$(mktemp)
"$VCC" "$f" "$qf" "$tf" 20 > "$stats" 2>/dev/null || { printf 'VC_FAIL\t%s\n' "$b" >> "${ROWS}/_failures.tsv"; rm -f "$stats"; exit 0; }
awk -F'\t' -v P="$b" -v Q="$q" -v T="$t" '
  /^matches/ {m=$2} /^mismatches/ {mm=$2} /^insertions/ {ins=$2} /^deletions/ {del=$2}
  /^target_cols/ {tc=$2} /^masked_cols/ {mc=$2} /^masked_runs/ {mr=$2}
  /^n_AC/ {ac=$2} /^n_AG/ {ag=$2} /^n_AT/ {at=$2} /^n_CG/ {cg=$2} /^n_CT/ {ct=$2} /^n_GT/ {gt=$2}
  /^cpg_mismatches/ {cpg=$2}
  END { pi=(tc>0? mm/tc : 0);
    printf "%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.9f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", P, Q, T, m, mm, ins, del, tc, mc, mr, pi, ac, ag, at, cg, ct, gt, cpg }
' "$stats" > "${ROWS}/${b}.row"
rm -f "$stats"
