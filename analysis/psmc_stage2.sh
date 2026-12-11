#!/usr/bin/env bash
#SBATCH --job-name=psmc_s2
#SBATCH --partition=workers,tux
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-4000
#SBATCH --requeue
#SBATCH -o /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/s2_%A_%a.out
#SBATCH -e /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/s2_%A_%a.err
# Stage 2: run PSMC on each 5 Mb window. The manifest holds every window; task i
# takes lines i, i+STRIDE, i+2*STRIDE, ... so a modest array covers ~131k windows
# with even load. The manifest is PER MODE (built by psmc_build_manifest.sh), so
# the default follows MODE instead of the legacy mixed windows_all.tsv. 8.5 GB
# measured per 5 Mb window, hence --mem=16G.
set -uo pipefail
ROOT=/moosefs/erikg/lewontin-paradox
source "$ROOT/analysis/psmc_common.sh"
MAN=${MAN:-$OUTDIR/windows_${MODE:-all}_sites.tsv}
IDX=${SLURM_ARRAY_TASK_ID:-1}
N=${SLURM_ARRAY_TASK_MAX:-4000}
[[ -s "$MAN" ]] || { echo "missing manifest $MAN"; exit 1; }
total=$(wc -l < "$MAN")
echo "[s2 $IDX] manifest $total lines, stride $N"

# A minority of windows make psmc hang indefinitely (seen: 4.9k het sites in 5 Mb,
# stalls after ~8 KB of output, while typical windows finish in ~1 s). Without a
# per-window timeout a single bad window blocks its array task forever, which is
# exactly what stalled the first submission at 8 windows/min. WD is generous
# relative to the ~1 s typical runtime.
WD=${WD:-60}
awk -v id="$IDX" -v n="$N" 'NR % n == id % n' "$MAN" | while IFS=$'\t' read -r win key mode nb; do
  [[ -s "${win%.psmcfa}.psmc" ]] && continue
  [[ -f "$win" ]] || { echo "MISSING $win"; continue; }
  if timeout "$WD" "$PSMC" $PSMC_OPTS -o "${win%.psmcfa}.psmc" "$win" </dev/null >/dev/null 2>&1; then
    rm -f "$win"
  else
    rc=$?
    rm -f "${win%.psmcfa}.psmc"          # discard partial output
    echo "TIMEOUT rc=$rc $win"
  fi
done
echo "[s2 $IDX] complete"
