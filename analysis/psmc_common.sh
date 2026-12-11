#!/usr/bin/env bash
# Shared helpers for the PSMC stages.
ROOT=${ROOT:-/moosefs/erikg/lewontin-paradox}
BIN=$ROOT/bin-cluster
PSMC=$ROOT/tools/psmc/psmc
SPLITFA=$ROOT/tools/psmc/utils/splitfa
P2P=$BIN/paf2psmc
TASKS=${TASKS:-$ROOT/results/vgp500/v1/psmc_tasks.tsv}
OUTDIR=${OUTDIR:-$ROOT/results/vgp500/v1/psmc}
PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
ALT=/moosefs/erikg/vgp/pri_alt/asm_alt
CACHE=/moosefs/erikg/vgp/pri_alt/asm_ncbi
PSMC_OPTS=${PSMC_OPTS:--N25 -t10 -r5 -p 4+25*2+4+6}

# task index -> "species mode"
#
# MODE set (all|gccons): task i is row i of the task file, and every row runs in
# that mode, so the array covers 1..number-of-species.
# MODE unset: task i is row (i+1)/2 with the modes alternating all, gccons, so
# the array covers 1..2*number-of-species.
#
# Rows are 1-based and there is no header in the task file: row 1 is the first
# species. Getting this off by one silently drops the first species and leaves
# the last array elements with no row at all.
task_row() {
  local i=$1 row mode key
  if [[ -n "${MODE:-}" ]]; then
    row=$i; mode=$MODE
  else
    row=$(( (i + 1) / 2 ))
    if (( i % 2 == 1 )); then mode=all; else mode=gccons; fi
  fi
  key=$(awk -F'\t' -v k="$row" 'NR==k {print $1; exit}' "$TASKS")
  [[ -n "$key" ]] || return 1
  printf '%s\t%s\n' "$key" "$mode"
}

find_asm() {
  local acc=$1 p
  for p in "$ALT/$acc.fna.gz" "$CACHE/$acc.fna.gz" "$CACHE/$acc.genomic.fna.gz" "$CACHE/$acc.genomic.fna"; do
    [[ -f "$p" ]] && { printf '%s\n' "$p"; return 0; }
  done
  return 1
}

# species mode outfile -> writes whole-genome psmcfa
make_psmcfa() {
  local key=$1 mode=$2 out=$3
  local a b mu gen
  read -r a b mu gen < <(awk -F'\t' -v k="$key" '$1==k {print $2, $3, $4, $5; exit}' "$TASKS")
  local pdir="$PAIR_ROOT/$key" paf
  paf=$(ls "$pdir"/*.1to1.paf.gz 2>/dev/null | head -1)
  [[ -f "$paf" ]] || return 1
  local qacc fa_q fa_o
  qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
  if [[ "$qacc" == "$a" ]]; then fa_q=$(find_asm "$a"); fa_o=$(find_asm "$b")
  else fa_q=$(find_asm "$b"); fa_o=$(find_asm "$a"); fi
  [[ -n "${fa_q:-}" && -n "${fa_o:-}" ]] || return 1
  $P2P "$paf" "$fa_q" "$fa_o" "$mode" 0 "$out" 0 1.0
}
