#!/bin/bash
# Copy one comparison's kept outputs off scrubbed into the study's data
# directory in this checkout, under the names the other RNA-seq studies
# commit, plus the run's trace into run/pipeline_info/. Run from the
# repository root.
#
#   harvest.sh <outdir> <comparison_id>
#
# Fails if a required file is missing, so a purge or a failed comparison is
# noticed at once rather than at commit time.
set -euo pipefail
OUT="${1:?outdir}"; CMP="${2:?comparison_id}"
STUDY=PROESTOU2023_DERMO_TOLERANCE
R="$OUT/rnaseq"; P="${STUDY}_${CMP}"
DEST="data/studies/$STUDY"
mkdir -p "$DEST/run/pipeline_info/$CMP"

cp -L "$R/standardized/${P}_dge_standardized.tsv" "$DEST/${P}_dge_standardized.tsv"
cp -L "$R/manifests/${P}_manifest.json"           "$DEST/${P}_workflow_manifest.json"
cp -L "$R/reports/${P}_rnaseq_report.html"        "$DEST/${P}_rnaseq_report.html"
cp -L "$R/deseq2/${P}_deseq2_design.json"         "$DEST/run/pipeline_info/$CMP/" 2>/dev/null || true
cp -L "$OUT/pipeline_info_${CMP}"/* "$DEST/run/pipeline_info/$CMP/" 2>/dev/null || true
echo "harvested $CMP -> $DEST"
