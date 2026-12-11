#!/usr/bin/env bash
# PSMC on every study species that has both a pri/alt 1:1 alignment and a
# generation time. Two runs per species:
#
#   all     every aligned site           -> Ne(t) from total heterozygosity
#   gccons  GC-conserving sites only     -> Ne(t) from variation gBGC cannot touch
#
# The pair matters: gBGC suppresses heterozygosity at W/S sites, which biases the
# all-sites run downward in exactly the species where conversion is strongest.
# Comparing the two within a species is calibration-free (mu and generation time
# cancel in the ratio); only the absolute scaling needs them.
#
#   run_psmc.sh pairs.tsv outdir [JOBS] [BASES] [NITER]
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$HERE/.."
P2P="$ROOT/bin/paf2psmc"
PSMC="${PSMC:-/tmp/psmc/psmc}"
PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
SHUO=/mnt/nvme2n1/shuoc/alt_genomes_copy
CACHE=/moosefs/erikg/vgp/pri_alt/asm_ncbi

find_asm() {
  local acc=$1 p
  for p in "$SHUO/$acc.fna.gz" "$CACHE/$acc.fna.gz" "$CACHE/$acc.genomic.fna.gz" "$CACHE/$acc.genomic.fna"; do
    [[ -f "$p" ]] && { printf '%s\n' "$p"; return 0; }
  done
  return 1
}

do_one() {
  local pairs=$1 outdir=$2 bases=$3 niter=$4 iid=$5
  local row key asm_a asm_b mu gen
  row=$(awk -F'\t' -v id="$iid" 'NR>1 && $1==id {print; exit}' "$pairs")
  [[ -n "$row" ]] || { echo "FAIL $iid: not in table" >&2; return 1; }
  IFS=$'\t' read -r key asm_a asm_b mu gen <<< "$row"

  local pdir="$PAIR_ROOT/$key"
  local paf="$pdir/$key.a_as_query.1to1.paf.gz"
  [[ -f "$paf" ]] || paf=$(ls "$pdir"/*.1to1.paf.gz 2>/dev/null | head -1)
  [[ -f "$paf" ]] || { echo "FAIL $key: no 1to1 PAF" >&2; return 1; }

  local qacc
  qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
  local fa_q fa_o
  if [[ "$qacc" == "$asm_a" ]]; then fa_q=$(find_asm "$asm_a"); fa_o=$(find_asm "$asm_b")
  else                               fa_q=$(find_asm "$asm_b"); fa_o=$(find_asm "$asm_a"); fi
  [[ -n "$fa_q" && -n "$fa_o" ]] || { echo "FAIL $key: missing assembly" >&2; return 1; }

  local d="$outdir/$key"; mkdir -p "$d"
  local mode
  for mode in all gccons; do
    local fa="$d/$key.$mode.psmcfa" res="$d/$key.$mode.psmc"
    [[ -s "$res" ]] && continue
    if [[ ! -s "$fa" ]]; then
      # per-contig cap must be well BELOW the total budget, otherwise one contig
      # consumes everything and the estimate reflects a single locus
      local percontig=$(( bases / 4 ))
      [[ $percontig -lt 50000 ]] && percontig=50000
      "$P2P" "$paf" "$fa_q" "$fa_o" "$mode" "$bases" "$fa" "$percontig" 0.05 >/dev/null 2>"$d/.err" \
        || { echo "FAIL $key $mode: psmcfa $(tail -1 "$d/.err")" >&2; continue; }
    fi
    "$PSMC" -N"$niter" -t8 -r5 -p "4+20*2+4" -o "$res" "$fa" >/dev/null 2>&1 \
      || { echo "FAIL $key $mode: psmc" >&2; continue; }
    rm -f "$fa"
    Rscript "$HERE/parse_psmc.R" "$res" "$mu" "$gen" "$key:$mode" "$d/$key.$mode.ne.tsv" \
      >/dev/null 2>&1 || echo "FAIL $key $mode: parse" >&2
  done
}

if [[ "${1:-}" == "--one" ]]; then
  do_one "$2" "$3" "$4" "$5" "$6"; exit $?
fi

PAIRS="${1:?usage: run_psmc.sh pairs.tsv outdir [JOBS] [BASES] [NITER]}"
OUTDIR="${2:?}"
JOBS="${3:-12}"; BASES="${4:-3000000}"; NITER="${5:-12}"
mkdir -p "$OUTDIR"
N=$(($(wc -l < "$PAIRS") - 1))
echo "species: $N  bases: $BASES  N-iter: $NITER  jobs: $JOBS" >&2
tail -n +2 "$PAIRS" | cut -f1 | xargs -P "$JOBS" -n1 bash "${BASH_SOURCE[0]}" --one "$PAIRS" "$OUTDIR" "$BASES" "$NITER" \
  > "$OUTDIR/run.log" 2>&1
echo "done; failures: $(grep -c FAIL "$OUTDIR/run.log" 2>/dev/null || echo 0)" >&2
