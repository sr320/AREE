#!/usr/bin/env bash
# Copy the kept outputs (dereferencing published symlinks) into
# data/studies/VENKATARAMAN2022_OA_GONAD_WGBS/ and build library_qc.tsv.
# Run from the study worktree.
set -euo pipefail
ID=VENKATARAMAN2022_OA_GONAD_WGBS
cmp=low_ph_vs_ambient
O=/Volumes/OWC-Express/aree/results/methylation/$ID/methylation
D=data/studies/$ID
P=${ID}_$cmp
gzip -9 -c "$O/standardized/${P}_dmr_standardized.tsv" > "$D/${P}_dmr_standardized.tsv.gz"
cp -L "$O/manifest/${P}_manifest.json" "$D/${P}_workflow_manifest.json"
cp -L "$O/report/${P}_report.html" "$D/${P}_methylation_report.html"
cp -L "$O/dmr/${P}_methylkit_qc.tsv" "$D/${P}_dmr_qc.tsv"
cp -L "$O/annotated/${P}_annotation_qc.tsv" "$D/"
mkdir -p "$D/run"
cp -L "$O/../pipeline_info/execution_trace.txt" "$D/run/execution_trace_full_run.txt"
{
  printf 'run_accession\tsample_id\tph_treatment\tsex\tgonad_stage\tread_pairs\tunique_mapping_pct\tduplicates_removed_pct\tcpg_methylation_pct\tchg_methylation_pct\tchh_methylation_pct\tpct_cytosines_passing_coverage\n'
  tail -n +2 "$D/samplesheet.tsv" | sort -t$'\t' -k2,2 | while IFS=$'\t' read -r sid run _ _ _ ph _ _ sex stage _; do
    a=$O/bismark_align/${run}_bismark_bt2_PE_report.txt
    s=$O/methylation_calls/${run}_bismark_bt2_pe.deduplicated_splitting_report.txt
    pairs=$(awk -F'\t' '/pairs analysed in total/{print $2}' "$a")
    map=$(awk -F'\t' '/Mapping efficiency/{gsub(/[% ]/,"",$2);print $2}' "$a")
    kept=$(grep -o 'leftover sequences: [0-9]* ([0-9.]*%' "$O/bismark_dedup/${run}_bismark_bt2_pe.deduplication_report.txt" | sed 's/.*(\(.*\)%/\1/')
    dup=$(awk -v k="$kept" 'BEGIN{printf "%.2f",100-k}')
    m(){ awk -F'\t' -v c="$1" '$0 ~ "C methylated in "c" context"{gsub(/[% ]/,"",$2);print $2}' "$s"; }
    cov=$(awk -F'\t' 'NR==2{print $5}' "$O/coverage_filtered/${run}.coverage_qc.tsv")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$run" "$sid" "$ph" "$sex" "$stage" "$pairs" "$map" "$dup" "$(m CpG)" "$(m CHG)" "$(m CHH)" "$cov"
  done
} > "$D/library_qc.tsv"
