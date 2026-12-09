#!/usr/bin/env bash
# WANG2020_TIDAL_HEAT_WGBS: the three comparisons not run on 2026-11-23..27.
# Each resumes the full run's session, so FastQC/Trim/Bismark/extractor/
# coverage tasks come from cache and only DMR -> report run per comparison.
# Launch from ~/github/AREE-WANG2020_TIDAL_HEAT_WGBS.
set -euo pipefail
R=$HOME/aree-runs/WANG2020_TIDAL_HEAT_WGBS
OWC=/Volumes/OWC-Express/aree
SESSION=8863170a-806a-45e9-b837-5626fa8a1693
[ -d "$OWC" ] || { echo "OWC-Express not mounted" >&2; exit 1; }
[ -d /Volumes/blue-block/aree ] || { echo "blue-block not mounted" >&2; exit 1; }
[ "$(basename "$PWD")" = "AREE-WANG2020_TIDAL_HEAT_WGBS" ] || { echo "launch from the study worktree" >&2; exit 1; }
export PATH="$HOME/aree-tools/bin:$PATH"
export TMPDIR=$OWC/tmp NXF_TEMP=$OWC/tmp
WORK=$OWC/work-methylation/WANG2020_TIDAL_HEAT_WGBS
OUT=$OWC/results/methylation/WANG2020_TIDAL_HEAT_WGBS
for cmp in ${*:-intertidal_vs_subtidal_6h_heat heat_35c_6h_vs_0h_subtidal heat_35c_6h_vs_0h_intertidal}; do
  cfg=$R/configs/comparison_$cmp.config
  cat > "$cfg" <<CFG
params.methylation.comparison_id = '$cmp'
params.methylation.sample_sheet  = 'data/studies/WANG2020_TIDAL_HEAT_WGBS/methylkit_samplesheet_$cmp.csv'
CFG
  echo "== $(date -u +%FT%TZ) START $cmp"
  nextflow run workflows/methylation -config config/WANG2020_TIDAL_HEAT_WGBS.config -c "$cfg" \
    -profile local,workstation -work-dir "$WORK" -resume "$SESSION" \
    --outdir "$OUT" --tracedir "$OUT/pipeline_info_$cmp" < /dev/null
  nextflow log | tail -1 >> "$R/run_remaining_comparisons_2026-11-30.session.tsv"
  echo "== $(date -u +%FT%TZ) DONE $cmp"
done
echo "== $(date -u +%FT%TZ) ALL DONE"
