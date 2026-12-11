#!/usr/bin/env bash
#SBATCH --job-name=psmc_man
#SBATCH --partition=workers,tux
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH -o /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/man_%j.out
#SBATCH -e /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/man_%j.err
# Concatenate the per-(species,mode) window manifests of one mode into the single
# list that stage 2 stridies across its array.
#
#   MODE=all|gccons [OUTDIR=...] psmc_build_manifest.sh      (via sbatch --export)
#   psmc_build_manifest.sh all
#
# The output name is per mode: stage 2 must never see windows from both modes,
# and the legacy windows_all.tsv mixes them.
set -uo pipefail
ROOT=${ROOT:-/moosefs/erikg/lewontin-paradox}
source "$ROOT/analysis/psmc_common.sh"
MODE=${MODE:-${1:-all}}
MAN="$OUTDIR/windows_${MODE}_sites.tsv"
: > "$MAN"
shopt -s nullglob
for f in "$OUTDIR"/*/windows/manifest_"$MODE".tsv; do cat "$f" >> "$MAN"; done
echo "mode: $MODE"
echo "manifest: $MAN"
echo "windows: $(wc -l < "$MAN")"
echo "species with a $MODE manifest: $(ls "$OUTDIR"/*/windows/manifest_"$MODE".tsv 2>/dev/null | wc -l)"
