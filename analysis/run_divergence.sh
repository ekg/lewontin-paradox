#!/usr/bin/env bash
# Polarized substitution spectra: one cross-species FastGA alignment per study
# species, exact-1:1 enforced, then counted directionally with the outgroup as
# the target (ancestral) sequence.
#
#   run_divergence.sh OUTGROUPS.tsv OUT.tsv [JOBS]
#   run_divergence.sh --one OUTGROUPS.tsv OUT.tsv ROW_INDEX     (internal)
#
# Pipeline per species (one flow):
#   1. download A_vs_B.paf.gz from the VGP all-vs-all (B = outgroup)
#   2. enforce exact 1:1 with the same function used for the pri/alt sets
#   3. vc_count, outgroup supplied as TARGET so direction is ancestral -> derived
#   4. emit GC-increasing vs GC-decreasing counts and their asymmetry
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${BIN:-$HERE/../bin/vc_count}"
S3=s3://genomeark/downstream_analyses/all_vs_all_alignments/FastGA
# the flat staging directory is the comprehensive copy: it holds both
# directions for a pair, whereas the per-accession FastGA/ dirs only hold each
# pair once and cover roughly half the accessions as query
FLAT=s3://genomeark/working/staging/all-vs-all-alignment
WORK="${WORK:-/moosefs/erikg/vgp/pri_alt/divergence}"
MASK="${MASK:-20}"

FIELDS=$'species\tkey\tasm_query\tasm_outgroup\tout_key\tdist\tnative_records\tretained_records\ttarget_cols\tmatches\tmismatches\tpi_snv\tgc_up\tgc_down\tasym\tgc_up_noncpg\tgc_down_noncpg\tasym_noncpg\tcpg_mismatches\tvalidated'

fa_of() { python3 -c "
import sys; sys.path.insert(0,'$HERE')
from vgp500_variant_fetch import resolve_local
print(resolve_local('$1') or '')"; }

do_one() {
  local tab=$1 out=$2 idx=$3
  local row species key asm_q
  local c1_asm c1_key c1_dist c2_asm c2_key c2_dist c3_asm c3_key c3_dist
  row=$(sed -n "${idx}p" "$tab")
  IFS=$'\t' read -r species key asm_q c1_asm c1_key c1_dist c2_asm c2_key c2_dist \
                   c3_asm c3_key c3_dist <<< "$row"
  [[ -n "${asm_q:-}" ]] || { echo "FAIL idx=$idx: bad row" >&2; return 1; }

  local fa_q; fa_q=$(fa_of "$asm_q")
  [[ -n "$fa_q" ]] || { echo "FAIL $key: missing FASTA for $asm_q" >&2; return 1; }

  # walk the ranked candidates; the nearest relative sometimes has no usable
  # cross-species alignment (FastGA writes an empty PAF)
  local i asm_o out_key dist fa_o d paf en got
  for i in 1 2 3; do
    asm_o=$(eval echo \$c${i}_asm); out_key=$(eval echo \$c${i}_key); dist=$(eval echo \$c${i}_dist)
    [[ -n "${asm_o:-}" && -n "${out_key:-}" ]] || continue
    fa_o=$(fa_of "$asm_o"); [[ -n "$fa_o" ]] || continue

    d="$WORK/$asm_q"; mkdir -p "$d"
    paf="$d/${asm_q}_vs_${asm_o}.paf.gz"; en="$d/${asm_q}_vs_${asm_o}.1to1.paf"
    got=0
    if [[ -s "$paf" ]]; then got=1; else
      local u
      for u in "$FLAT/${asm_q}_${asm_o}.ani50-2.aln.paf.gz" \
               "$FLAT/${asm_o}_${asm_q}.ani50-2.aln.paf.gz" \
               "$S3/$asm_q/${asm_q}_vs_${asm_o}.paf.gz" \
               "$S3/$asm_o/${asm_o}_vs_${asm_q}.paf.gz"; do
        if aws s3 cp --no-sign-request --only-show-errors "$u" "$paf" 2>/dev/null; then got=1; break; fi
      done
    fi
    [[ $got -eq 1 ]] || { rm -f "$paf"; continue; }

    if [[ ! -s "$en" ]]; then
      if ! python3 "$HERE/paf_1to1.py" "$paf" "$en" > "$en.stats" 2>/dev/null; then
        rm -f "$en"; continue          # empty alignment: try next candidate
      fi
    fi
    [[ -s "$en" ]] || { rm -f "$en"; continue; }

    # Pass the FASTAs in the PAF's OWN order and tell vc_count which side is
    # ancestral. CpG context is then always evaluated on the ancestral molecule,
    # which is orientation-invariant; no post-hoc sign flipping is needed because
    # vc_count orders the 12-class counts as [ancestral][derived] itself.
    local q flip qacc fq fo anc_side
    qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
    if [[ "$qacc" == "$asm_q" ]]; then fq=$fa_q; fo=$fa_o; anc_side=target
    else                           fq=$fa_o; fo=$fa_q; anc_side=query; fi
    flip=0

    q=$(mktemp)
    if ! "$BIN" "$en" "$fq" "$fo" "$MASK" 8000000 "$anc_side" > "$q" 2>"$q.err"; then
      rm -f "$q" "$q.err"; continue
    fi
    rm -f "$q.err"

    awk -F'\t' -v OFS='\t' -v sp="$species" -v k="$key" -v aq="$asm_q" -v ao="$asm_o" \
        -v ok="$out_key" -v di="$dist" -v flip="$flip" '
      { v[$1]=$2 }
      END {
        if (v["target_cols"] + 0 == 0) exit 1
        if (flip + 0 == 1) {
          t = v["gc_up"]; v["gc_up"] = v["gc_down"]; v["gc_down"] = t
          t = v["gc_up_noncpg"]; v["gc_up_noncpg"] = v["gc_down_noncpg"]; v["gc_down_noncpg"] = t
          v["asym"] = -v["asym"] + 0; v["asym_noncpg"] = -v["asym_noncpg"] + 0
        }
        tot_up = v["gc_up"] + 0; tot_dn = v["gc_down"] + 0
        val = (tot_up + tot_dn > 0) ? "yes" : "NO"
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
          sp,k,aq,ao,ok,di, v["native_records"], v["retained_records"], v["target_cols"],
          v["matches"], v["mismatches"], v["pi_snv"], v["gc_up"], v["gc_down"], v["asym"],
          v["gc_up_noncpg"], v["gc_down_noncpg"], v["asym_noncpg"], v["cpg_mismatches"], val
      }' "$q" >> "$out" && { rm -f "$q"; return 0; }
    rm -f "$q"
  done
  echo "FAIL $key: no usable alignment for any of 3 candidates" >&2
  return 1
}

if [[ "${1:-}" == "--one" ]]; then
  do_one "$2" "$3" "$4"; exit $?
fi

TAB="${1:?usage: run_divergence.sh OUTGROUPS.tsv OUT.tsv [JOBS]}"
OUT="${2:?}"
JOBS="${3:-12}"
mkdir -p "$WORK"
[[ -x "$BIN" ]] || { echo "error: $BIN not built" >&2; exit 1; }

[[ -s "$OUT" ]] || printf '%s\n' "$FIELDS" > "$OUT"

TASK=$(mktemp)
tail -n +2 "$TAB" > "$TASK.all"
if [[ $(wc -l < "$OUT") -gt 1 ]]; then
  tail -n +2 "$OUT" | cut -f2 | sort -u > /tmp/done_div.txt
  echo "resuming: $(wc -l < /tmp/done_div.txt) already done" >&2
  awk -F'\t' -v OFS='\t' 'NR==FNR{d[$1]=1; next} !($2 in d)' /tmp/done_div.txt "$TASK.all" > "$TASK"
else
  cp "$TASK.all" "$TASK"
fi
rm -f "$TASK.all"
N=$(wc -l < "$TASK"); TAB="$TASK"
echo "species to process: $N" >&2
seq 1 "$N" | xargs -P "$JOBS" -n1 bash "${BASH_SOURCE[0]}" --one "$TAB" "$OUT" >> "$OUT"
echo "rows: $(( $(wc -l < "$OUT") - 1 ))" >&2
echo "validated: $(tail -n +2 "$OUT" | rev | cut -f1 | rev | sort | uniq -c | tr '\n' ' ')" >&2
