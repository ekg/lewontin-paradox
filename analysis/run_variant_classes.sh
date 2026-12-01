#!/usr/bin/env bash
# Run vc_count over every pair, both directions, emitting one TSV row per
# direction. Each direction is validated against the committed pi artifacts
# (.complete.json) before it is recorded, so a name or coordinate mismatch
# cannot pass silently.
#
#   run_variant_classes.sh PAIRS.tsv OUT.tsv [JOBS]
#   run_variant_classes.sh --one PAIRS.tsv PAIR_ID        (internal)
#
# PAIRS.tsv columns: pair_id, species, asm_a, asm_b
#
# Only a pair_id is ever passed between processes, and each worker looks up its
# own row, so species names containing spaces/quotes need no escaping.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${BIN:-$HERE/../bin/vc_count}"
PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
SHUO=/mnt/nvme2n1/shuoc/alt_genomes_copy
CACHE=/moosefs/erikg/vgp/pri_alt/asm_ncbi

FIELDS=$'pair_id\tspecies\tdirection\tasm_query\tasm_target\tmatches\tmismatches\ttarget_cols\tpi_snv\tgc_changing\tgc_conserving\tclassified\tunclassified\tcpg_mismatches\tn_AC\tn_AG\tn_AT\tn_CG\tn_CT\tn_GT\tf_gc_changing\tpi_gc_changing\tpi_gc_conserving\tmasked_runs\tcpg_AC\tcpg_AG\tcpg_AT\tcpg_CG\tcpg_CT\tcpg_GT\tnoncpg_classified\tnoncpg_gc_changing\tnoncpg_gc_conserving\tf_gc_changing_noncpg\tpi_gc_changing_noncpg\tpi_gc_conserving_noncpg\tvalidated'

find_asm() {
  local acc=$1 p
  for p in "$SHUO/$acc.fna.gz" "$CACHE/$acc.fna.gz" \
           "$CACHE/$acc.genomic.fna.gz" "$CACHE/$acc.genomic.fna"; do
    [[ -f "$p" ]] && { printf '%s\n' "$p"; return 0; }
  done
  return 1
}

do_one() {
  local pairs=$1 pair_id=$2
  local row species asm_a asm_b fa_a fa_b
  row=$(awk -F'\t' -v p="$pair_id" 'NR>1 && $1==p {print; exit}' "$pairs")
  [[ -n "$row" ]] || { echo "FAIL $pair_id: not in $pairs" >&2; return 1; }
  IFS=$'\t' read -r _ species asm_a asm_b _rest <<< "$row"

  fa_a=$(find_asm "$asm_a") || { echo "FAIL $pair_id: no assembly for $asm_a" >&2; return 1; }
  fa_b=$(find_asm "$asm_b") || { echo "FAIL $pair_id: no assembly for $asm_b" >&2; return 1; }

  local pdir="$PAIR_ROOT/$pair_id" paf qacc qfa tfa tacc out q
  # authoritative direction list + expected counts (excludes leftover
  # alt_as_query duplicates that are not part of the committed artifacts)
  local dirs
  dirs=$(awk -f "$HERE/paf_expected.awk" "$pdir/.complete.json")
  [[ -n "$dirs" ]] || { echo "FAIL $pair_id: no per_direction counts" >&2; return 1; }

  local dir em et ec
  while IFS=$'\t' read -r dir em et ec; do
    [[ -n "$dir" ]] || continue
    paf="$pdir/$pair_id.$dir.1to1.paf.gz"
    if [[ ! -f "$paf" ]]; then
      echo "FAIL $pair_id $dir: missing $paf" >&2; continue
    fi

    # the query assembly is named inside the PAF; direction keys vary across the
    # run (a_/b_ for newer pairs, pri_/alt_ for older), so never assume
    qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
    if [[ "$qacc" == "$asm_a" ]]; then qfa=$fa_a; tfa=$fa_b; tacc=$asm_b
    else                                qfa=$fa_b; tfa=$fa_a; tacc=$asm_a; fi

    q=$(mktemp)
    if ! "$BIN" "$paf" "$qfa" "$tfa" > "$q" 2>"$q.err"; then
      echo "FAIL $pair_id $dir: $(head -1 "$q.err")" >&2; rm -f "$q" "$q.err"; continue
    fi
    rm -f "$q.err"

    awk -F'\t' -v OFS='\t' -v pair="$pair_id" -v sp="$species" -v dir="$dir" \
        -v qa="$qacc" -v ta="$tacc" -v em="$em" -v et="$et" -v ec="$ec" '
      { v[$1]=$2 }
      END {
        val = (v["mismatches"]==em && v["matches"]==et && v["target_cols"]==ec) ? "yes" : "NO"
        print pair, sp, dir, qa, ta, v["matches"], v["mismatches"], v["target_cols"],
              v["pi_snv"], v["gc_changing"], v["gc_conserving"], v["classified"],
              v["unclassified"], v["cpg_mismatches"], v["n_AC"], v["n_AG"], v["n_AT"],
              v["n_CG"], v["n_CT"], v["n_GT"], v["f_gc_changing"], v["pi_gc_changing"],
              v["pi_gc_conserving"], v["masked_runs"],
              v["cpg_AC"], v["cpg_AG"], v["cpg_AT"], v["cpg_CG"], v["cpg_CT"], v["cpg_GT"],
              v["noncpg_classified"], v["noncpg_gc_changing"], v["noncpg_gc_conserving"],
              v["f_gc_changing_noncpg"], v["pi_gc_changing_noncpg"],
              v["pi_gc_conserving_noncpg"], val
      }' "$q"
    rm -f "$q"
  done <<< "$dirs"
}

if [[ "${1:-}" == "--one" ]]; then
  do_one "$2" "$3"
  exit $?
fi

PAIRS="${1:?usage: run_variant_classes.sh PAIRS.tsv OUT.tsv [JOBS]}"
OUT="${2:?}"
JOBS="${3:-12}"
[[ -x "$BIN" ]] || { echo "error: $BIN not built (run analysis/build_vc_count.sh)" >&2; exit 1; }

[[ -s "$OUT" ]] || printf '%s\n' "$FIELDS" > "$OUT"

DONE=$(mktemp)
tail -n +2 "$OUT" 2>/dev/null | cut -f1 | sort -u > "$DONE"
TODO=$(mktemp)
awk -F'\t' 'NR>1 && $1!="" {print $1}' "$PAIRS" | sort -u | grep -vxF -f "$DONE" > "$TODO" || true
echo "pairs to run: $(wc -l < "$TODO")" >&2

SELF="$HERE/$(basename "${BASH_SOURCE[0]}")"
cat "$TODO" | xargs -P "$JOBS" -n1 bash "$SELF" --one "$PAIRS" >> "$OUT"
rm -f "$DONE" "$TODO"

echo "rows: $(( $(wc -l < "$OUT") - 1 ))" >&2
echo "validated: $(tail -n +2 "$OUT" | rev | cut -f1 | rev | sort | uniq -c | tr '\n' ' ')" >&2
