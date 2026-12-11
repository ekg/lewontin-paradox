#!/usr/bin/env bash
# Submit the all-sites PSMC chain for a task list:
#
#   stage1 windows -> build per-mode manifest -> stage2 per-window fits -> stage3 aggregate
#
#   submit_psmc_allsites.sh <tasks.tsv> <label> [stage2_array_size]
#
# All-sites (MODE=all) only. GC-conserving sites are not run: 52% of 5 Mb
# gccons windows hang and the fits are degenerate (NE_FROM_GCONSERVING.md).
#
# Dependencies use afterany, not afterok: with afterok a single failed array
# element never releases the chain, which is how the first submission deadlocked.
#
# Run from a login node that has sbatch (octopus01).
set -uo pipefail
ROOT=${ROOT:-/moosefs/erikg/lewontin-paradox}
TASKS=$(readlink -f "${1:?usage: submit_psmc_allsites.sh <tasks.tsv> <label> [stage2_array_size]}")
LABEL=${2:?label required, e.g. pilot or full}
S2N=${3:-4000}
OUTDIR=$ROOT/results/vgp500/v1/psmc
MAN=$OUTDIR/windows_all_sites.tsv
NROWS=$(wc -l < "$TASKS")
[[ $NROWS -gt 0 ]] || { echo "empty task list $TASKS"; exit 1; }
mkdir -p "$OUTDIR/logs"

submit() {
  sbatch --parsable --export=ALL,MODE=all,TASKS="$TASKS",OUTDIR="$OUTDIR" "$@"
}

s1=$(submit --job-name="psmc_s1_$LABEL" --partition=workers,tux --array=1-"$NROWS" \
      "$ROOT/analysis/psmc_stage1.sh") || exit 1
man=$(sbatch --parsable --export=ALL,MODE=all,OUTDIR="$OUTDIR" \
      --job-name="psmc_man_$LABEL" --partition=workers,tux --dependency=afterany:"$s1" \
      "$ROOT/analysis/psmc_build_manifest.sh") || exit 1
s2=$(sbatch --parsable --export=ALL,MODE=all,MAN="$MAN",TASKS="$TASKS",OUTDIR="$OUTDIR" \
      --job-name="psmc_s2_$LABEL" --partition=workers,tux --array=1-"$S2N" \
      --dependency=afterany:"$man" "$ROOT/analysis/psmc_stage2.sh") || exit 1
s3=$(submit --job-name="psmc_s3_$LABEL" --partition=workers,tux --array=1-"$NROWS" \
      --dependency=afterany:"$s2" "$ROOT/analysis/psmc_stage3.sh") || exit 1

REG=$OUTDIR/submission_$LABEL.tsv
{
  printf "stage\tjob_id\tarray\tdependency\n"
  printf "s1_windows\t%s\t1-%s\t-\n" "$s1" "$NROWS"
  printf "manifest\t%s\t-\tafterany:%s\n" "$man" "$s1"
  printf "s2_psmc\t%s\t1-%s\tafterany:%s\n" "$s2" "$S2N" "$man"
  printf "s3_aggregate\t%s\t1-%s\tafterany:%s\n" "$s3" "$NROWS" "$s2"
} | tee "$REG"

cat <<EOF
label:    $LABEL
tasks:    $TASKS ($NROWS species, MODE=all)
manifest: $MAN
registry: $REG
check:    squeue -u \$USER -n psmc_s1_$LABEL,psmc_man_$LABEL,psmc_s2_$LABEL,psmc_s3_$LABEL
after:    sacct -j $s1,$man,$s2,$s3 --format=JobID%20,JobName%16,State,ExitCode,Elapsed
EOF
