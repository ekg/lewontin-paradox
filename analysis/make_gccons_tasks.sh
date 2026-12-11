#!/usr/bin/env bash
# Build (a) the gccons-only species task list from the per-species manifests and
# (b) the gccons-only window manifest, for a single-mode PSMC run.
set -uo pipefail
ROOT=/moosefs/erikg/lewontin-paradox
P=$ROOT/results/vgp500/v1/psmc
ALL=$ROOT/results/vgp500/v1/psmc_tasks.tsv
: > "$P/windows_gccons.tsv"
: > "$P/tasks_gccons.tsv"
for m in "$P"/*/windows/manifest_gccons.tsv; do
  [[ -f "$m" ]] || continue
  cat "$m" >> "$P/windows_gccons.tsv"
  key=$(awk -F'\t' 'NR==1{print $2}' "$m")
  awk -F'\t' -v k="$key" '$1==k {print; exit}' "$ALL" >> "$P/tasks_gccons.tsv"
done
echo "windows: $(wc -l < "$P/windows_gccons.tsv")"
echo "species: $(wc -l < "$P/tasks_gccons.tsv")"
