#!/usr/bin/env bash
#SBATCH --job-name=vgp_psmc
#SBATCH --output=/moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/%x_%A_%a.out
#SBATCH --error=/moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/%x_%A_%a.err
#SBATCH --partition=workers
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=12:00:00
#SBATCH --array=1-328
#SBATCH --requeue
#
# One task = one species, both PSMC modes (all sites, GC-conserving only).
# Single-threaded; PSMC is not parallel. Memory is modest because the input is
# capped at BASES aligned bases.
#
# Input sizes matter more than anything else here: at 8 Mb with -N20 the theta
# estimates were unusable (theta/pi ranged 0.07 to 3.25 at the 5th/95th
# percentiles). These settings use a much larger input and more EM iterations.
set -uo pipefail
ROOT=/moosefs/erikg/lewontin-paradox
BIN=$ROOT/bin-cluster
PSMC=$ROOT/tools/psmc/psmc
P2P=$BIN/paf2psmc
TASKS=${TASKS:-$ROOT/results/vgp500/v1/psmc_tasks.tsv}
OUTDIR=${OUTDIR:-$ROOT/results/vgp500/v1/psmc}
PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
ALT=/moosefs/erikg/vgp/pri_alt/asm_alt
CACHE=/moosefs/erikg/vgp/pri_alt/asm_ncbi
BASES=${BASES:-30000000}
NITER=${NITER:-25}
IDX=${SLURM_ARRAY_TASK_ID:-1}

find_asm() {
  local acc=$1 p
  for p in "$ALT/$acc.fna.gz" "$CACHE/$acc.fna.gz" "$CACHE/$acc.genomic.fna.gz" "$CACHE/$acc.genomic.fna"; do
    [[ -f "$p" ]] && { printf '%s\n' "$p"; return 0; }
  done
  return 1
}

row=$(awk -F'\t' -v i="$IDX" 'NR>1 && NR-1==i {print; exit}' "$TASKS")
[[ -n "$row" ]] || { echo "no task $IDX"; exit 1; }
IFS=$'\t' read -r key asm_a asm_b mu gen <<< "$row"
echo "[task $IDX] $key mu=$mu gen=$gen"

pdir="$PAIR_ROOT/$key"
paf=$(ls "$pdir"/*.1to1.paf.gz 2>/dev/null | head -1)
[[ -f "$paf" ]] || { echo "FAIL $key: no 1to1 PAF"; exit 1; }

qacc=$(zcat "$paf" | head -1 | cut -f1 | grep -oE '^GC[AF]_[0-9]+\.[0-9]+')
if [[ "$qacc" == "$asm_a" ]]; then
  fa_q=$(find_asm "$asm_a"); fa_o=$(find_asm "$asm_b")
else
  fa_q=$(find_asm "$asm_b"); fa_o=$(find_asm "$asm_a")
fi
[[ -n "${fa_q:-}" && -n "${fa_o:-}" ]] || { echo "FAIL $key: missing assembly (q=${fa_q:-none} o=${fa_o:-none})"; exit 1; }

d="$OUTDIR/$key"; mkdir -p "$d"
percontig=$(( BASES / 25 ))
[[ $percontig -lt 200000 ]] && percontig=200000

for mode in all gccons; do
  fa="$d/$key.$mode.psmcfa"; res="$d/$key.$mode.psmc"
  [[ -s "$res" ]] && { echo "  $mode: cached"; continue; }
  $P2P "$paf" "$fa_q" "$fa_o" "$mode" "$BASES" "$fa" "$percontig" 0.05 2>"$d/.$mode.err" \
    || { echo "FAIL $key $mode: psmcfa $(tail -1 "$d/.$mode.err")"; continue; }
  $PSMC -N"$NITER" -t10 -r5 -p "4+25*2+4+6" -o "$res" "$fa" >/dev/null 2>&1 \
    || { echo "FAIL $key $mode: psmc"; continue; }
  rm -f "$fa"
  Rscript "$ROOT/analysis/parse_psmc.R" "$res" "$mu" "$gen" "$key:$mode" "$d/$key.$mode.ne.tsv" \
    >/dev/null 2>&1 || echo "FAIL $key $mode: parse"
  echo "  $mode: done"
done
echo "[task $IDX] complete"
