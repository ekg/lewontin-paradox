#!/usr/bin/env bash
#SBATCH --job-name=psmc_s3
#SBATCH --partition=workers,tux
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --array=1-656
#SBATCH --requeue
#SBATCH -o /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/s3_%A_%a.out
#SBATCH -e /moosefs/erikg/lewontin-paradox/results/vgp500/v1/psmc/logs/s3_%A_%a.err
# Stage 3: aggregate per-window PSMC fits for one (species, mode).
#
# MODE=all aggregates the all-sites run (the one that works); MODE unset walks
# both modes, one species row per two array tasks (see task_row).
#
# Robustness matters here: individual 5 Mb windows can produce degenerate fits
# (theta in the tens or thousands), and a plain mean over windows is destroyed
# by even one of them -- the first version of this stage returned Ne ~1e10.
# So we use the MEDIAN over windows, and drop windows whose theta is outside a
# sane band before computing it. Per-interval lambda is likewise a median.
set -uo pipefail
ROOT=/moosefs/erikg/lewontin-paradox
source "$ROOT/analysis/psmc_common.sh"
idx=${SLURM_ARRAY_TASK_ID:-1}
row=$(task_row "$idx") || { echo "no task $idx"; exit 1; }
IFS=$'\t' read -r key mode <<< "$row"
d="$OUTDIR/$key"
mapfile -t wins < <(ls "$d/windows/${mode}"_*.psmc 2>/dev/null)
(( ${#wins[@]} > 0 )) || { echo "no windows for $key $mode"; exit 1; }
read -r a b mu gen < <(awk -F'\t' -v k="$key" '$1==k {print $2, $3, $4, $5; exit}' "$TASKS")
out="$d/$key.$mode.ne.tsv"

awk -F'\t' -v OFS='\t' -v mu="$mu" -v gen="$gen" -v label="$key:$mode" '
  $1=="TR" { th[FILENAME]=$2+0 }
  $1=="RS" { k=$2+0; tt[FILENAME,k]=$3+0; lm[FILENAME,k]=$4+0; if(k>maxk) maxk=k }
  END {
    # ---- robust theta: median over windows with a sane theta ----
    n=0
    for (f in th) if (th[f] > 0 && th[f] < 1.0) { vals[++n]=th[f] }
    if (n == 0) exit 1
    asort(vals)
    theta = (n % 2) ? vals[(n+1)/2] : (vals[n/2] + vals[n/2+1]) / 2
    # keep only windows within 10x (either way) of that median
    nused=0
    for (f in th) if (th[f] > theta/10 && th[f] < theta*10) { used[f]=1; nused++ }
    if (nused == 0) exit 1
    N0 = theta / (4*mu)
    print "label","interval","years_before_present","Ne","theta","mu","gen_years","n_used","n_total"
    for (k=0; k<=maxk; k++) {
      m=0; ts=0
      for (f in used) if ((f,k) in lm) { lam[++m]=lm[f,k]; tv[++m]=tt[f,k] }
      if (m == 0) continue
      asort(lam); asort(tv)
      medlam = (m % 2) ? lam[(m+1)/2] : (lam[m/2]+lam[m/2+1])/2
      medt   = (m % 2) ? tv[(m+1)/2]  : (tv[m/2]+tv[m/2+1])/2
      printf "%s\t%d\t%.1f\t%.1f\t%.9f\t%.3g\t%.4g\t%d\t%d\n", label, k, medt*2*N0*gen, medlam*N0, theta, mu, gen, m, n
      delete lam; delete tv
    }
  }' "${wins[@]}" > "$out" 2>/dev/null || { echo "FAIL $key aggregate"; exit 1; }
echo "[s3 $idx] $key $mode -> $(($(wc -l < "$out")-1)) rows from ${#wins[@]} windows"
