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
WORK="${WORK:-/moosefs/erikg/vgp/pri_alt/divergence}"
MASK="${MASK:-20}"

FIELDS=$'species\tkey\tasm_query\tasm_outgroup\tout_key\tdist\tnative_records\tretained_records\ttarget_cols\tmatches\tmismatches\tpi_snv\tgc_up\tgc_down\tasym\tgc_up_noncpg\tgc_down_noncpg\tasym_noncpg\tcpg_mismatches\tvalidated'

fa_of() { python3 -c "
import sys; sys.path.insert(0,'$HERE')
from vgp500_variant_fetch import resolve_local
print(resolve_local('$1') or '')"; }

do_one() {
  local tab=$1 out=$2 idx=$3
  local row species key asm_q asm_o out_key dist
  row=$(sed -n "${idx}p" "$tab")
  IFS=$'\t' read -r species key asm_q asm_o out_key dist <<< "$row"
  [[ -n "${asm_q:-}" && -n "${asm_o:-}" ]] || { echo "FAIL idx=$idx: bad row" >&2; return 1; }

  local fa_q fa_o
  fa_q=$(fa_of "$asm_q"); fa_o=$(fa_of "$asm_o")
  [[ -n "$fa_q" && -n "$fa_o" ]] || { echo "FAIL $key: missing FASTA" >&2; return 1; }

  local d="$WORK/$asm_q"; mkdir -p "$d"
  # each unordered pair is stored in exactly ONE direction, under one of the two
  # accessions' directories, so try forward then reverse
  local paf="$d/${asm_q}_vs_${asm_o}.paf.gz" en="$d/${asm_q}_vs_${asm_o}.1to1.paf"
  if [[ ! -s "$paf" ]]; then
    if ! aws s3 cp --no-sign-request --only-show-errors \
         "$S3/$asm_q/${asm_q}_vs_${asm_o}.paf.gz" "$paf" 2>/dev/null; then
      if ! aws s3 cp --no-sign-request --only-show-errors \
           "$S3/$asm_o/${asm_o}_vs_${asm_q}.paf.gz" "$paf" 2>/dev/null; then
        echo "FAIL $key: no PAF either direction ($asm_q vs $asm_o)" >&2; return 1
      fi
    fi
  fi
  # whichever orientation we got, find out which assembly is the PAF query
  local qacc flip
  qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
  if [[ "$qacc" == "$asm_q" ]]; then flip=0; else flip=1; fi
  local stats
  if [[ ! -s "$en" ]]; then
    stats=$(python3 "$HERE/paf_1to1.py" "$paf" "$en") || { echo "FAIL $key: 1to1" >&2; return 1; }
    printf '%s\n' "$stats" > "$en.stats"
  fi
  [[ -s "$en" ]] || { echo "FAIL $key: empty 1to1" >&2; return 1; }

  local fq fo
  if [[ $flip -eq 0 ]]; then fq=$fa_q; fo=$fa_o; else fq=$fa_o; fo=$fa_q; fi
  local q; q=$(mktemp)
  "$BIN" "$en" "$fq" "$fo" "$MASK" > "$q" 2>"$q.err" \
    || { echo "FAIL $key: vc_count $(head -1 "$q.err")" >&2; rm -f "$q" "$q.err"; return 1; }
  rm -f "$q.err"

  awk -F'\t' -v OFS='\t' -v sp="$species" -v k="$key" -v aq="$asm_q" -v ao="$asm_o" \
      -v ok="$out_key" -v di="$dist" -v flip="$flip" '
    { v[$1]=$2 }
    END {
      # when the PAF ran outgroup-as-query, its target is the study species, so
      # gc_up/gc_down are measured outside-in and must be swapped back
      if (flip + 0 == 1) {
        t = v["gc_up"]; v["gc_up"] = v["gc_down"]; v["gc_down"] = t
        t = v["gc_up_noncpg"]; v["gc_up_noncpg"] = v["gc_down_noncpg"]; v["gc_down_noncpg"] = t
        v["asym"] = -v["asym"] + 0; v["asym_noncpg"] = -v["asym_noncpg"] + 0
      }
      tot_up = v["gc_up"] + 0; tot_dn = v["gc_down"] + 0
      val = (v["unclassified"] + 0 == 0 && tot_up + tot_dn > 0) ? "yes" : "NO"
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
        sp,k,aq,ao,ok,di, v["native_records"], v["retained_records"], v["target_cols"],
        v["matches"], v["mismatches"], v["pi_snv"], v["gc_up"], v["gc_down"], v["asym"],
        v["gc_up_noncpg"], v["gc_down_noncpg"], v["asym_noncpg"], v["cpg_mismatches"], val
    }' "$q" >> "$out"
  rm -f "$q"
}

if [[ "${1:-}" == "--one" ]]; then
  do_one "$2" "$3" "$4"; exit $?
fi

TAB="${1:?usage: run_divergence.sh OUTGROUPS.tsv OUT.tsv [JOBS]}"
OUT="${2:?}"
JOBS="${3:-12}"
mkdir -p "$WORK"
[[ -x "$BIN" ]] || { echo "error: $BIN not built" >&2; exit 1; }

if [[ ! -s "$OUT" ]]; then printf '%s\n' "$FIELDS" > "$OUT"; else
  # resumable: drop rows already present
  tail -n +2 "$OUT" | cut -f1 | sort -u > /tmp/done_div.txt
  awk -F'\t' 'NR==1 || !($1 in d)' d=/dev/null "$TAB" > /dev/null 2>&1 || true
fi

TASK=$(mktemp); tail -n +2 "$TAB" > "$TASK"; N=$(wc -l < "$TASK"); TAB="$TASK"
echo "species to process: $N" >&2
seq 1 "$N" | xargs -P "$JOBS" -n1 bash "${BASH_SOURCE[0]}" --one "$TAB" "$OUT" >> "$OUT"
echo "rows: $(( $(wc -l < "$OUT") - 1 ))" >&2
echo "validated: $(tail -n +2 "$OUT" | rev | cut -f1 | rev | sort | uniq -c | tr '\n' ' ')" >&2
