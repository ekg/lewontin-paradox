#!/usr/bin/env bash
#SBATCH --job-name=psmc_s1
#SBATCH --partition=workers,tux
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-656
#SBATCH --requeue
#SBATCH -o /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/s1_%A_%a.out
#SBATCH -e /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/s1_%A_%a.err
# Stage 1: for one (species, mode) emit the whole-genome psmcfa, then cut it into
# 5 Mb windows. 5 Mb windows are used because a 140-200 Mb contiguous input makes
# PSMC estimate theta ~3x too low (0.0015 vs the independently measured pi of
# 0.0039), while the mean over 5 Mb windows lands at 0.87*pi.
#
# MODE=all  every aligned site       -- the run that works
# MODE=gccons GC-conserving sites    -- abandoned: 52% of windows hang, theta
#                                      off by up to 1000x
# The window manifest, not the whole-genome psmcfa, is the unit of work: the
# whole-genome file is deleted once split and is only rebuilt when the manifest
# for that mode is missing.
set -uo pipefail
ROOT=/moosefs/erikg/lewontin-paradox
source "$ROOT/analysis/psmc_common.sh"
idx=${SLURM_ARRAY_TASK_ID:-1}
row=$(task_row "$idx") || { echo "no task $idx"; exit 1; }
IFS=$'\t' read -r key mode <<< "$row"
echo "[s1 $idx] $key $mode"

d="$OUTDIR/$key"; mkdir -p "$d/windows"
MAN="$d/windows/manifest_$mode.tsv"

if [[ ! -s "$MAN" ]]; then
  whole="$d/$key.$mode.psmcfa"
  [[ -s "$whole" ]] || make_psmcfa "$key" "$mode" "$whole" || { echo "FAIL $key $mode psmcfa"; exit 1; }
  "$SPLITFA" "$whole" 5000000 2>/dev/null \
    | awk -v outdir="$d/windows" -v pref="$mode" '
      /^>/{n++; f=sprintf("%s/%s_%05d.psmcfa", outdir, pref, n)}
      {print > f}'
  # count bases per window; the manifest must be PER MODE, since the two modes
  # run as separate array tasks on the same species directory and would clobber
  # a shared manifest
  : > "$MAN.tmp"
  for w in "$d/windows/$mode"_*.psmcfa; do
    [[ -f $w ]] || continue
    nb=$(grep -v '^>' "$w" | tr -d '\n' | wc -c)
    printf "%s\t%s\t%s\t%s\n" "$w" "$key" "$mode" "$nb" >> "$MAN.tmp"
  done
  mv "$MAN.tmp" "$MAN"
  rm -f "$whole"
fi
echo "[s1 $idx] $key $mode windows: $(wc -l < "$MAN")"
