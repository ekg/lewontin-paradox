#!/usr/bin/env bash
set -u
SW11=/moosefs/erikg/vgp/pri_alt/results/pairs_sw11
OUT=/moosefs/erikg/vgp/pri_alt/results/variant_classes_sw11
mkdir -p "$OUT/rows"
ls "$SW11"/*.paf | xargs -P 32 -I{} /moosefs/erikg/lewontin-paradox/analysis/sw11_worker.sh {} "$OUT/rows"
printf 'pair_dir\tquery\ttarget\tmatches\tmismatches\tinsertions\tdeletions\ttarget_cols\tmasked_cols\tmasked_runs\tpi_snv\tn_AC\tn_AG\tn_AT\tn_CG\tn_CT\tn_GT\tcpg_mismatches\n' > "$OUT/all_sw11.tsv"
cat "$OUT"/rows/*.row | sort >> "$OUT/all_sw11.tsv"
echo "SW11_STAGE2_DONE rows=$(( $(wc -l < "$OUT/all_sw11.tsv") - 1 )) failures=$(wc -l < "$OUT/rows/_failures.tsv" 2>/dev/null || echo 0) missing_fastas=$(wc -l < "$OUT/rows/_missing.tsv" 2>/dev/null || echo 0)"
