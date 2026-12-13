#!/usr/bin/env bash
# Copy one comparison's kept outputs (dereferencing published symlinks) into
# data/studies/WANG2020_TIDAL_HEAT_WGBS/. Run from the study worktree.
set -euo pipefail
cmp=$1
O=/Volumes/OWC-Express/aree/results/methylation/WANG2020_TIDAL_HEAT_WGBS/methylation
D=data/studies/WANG2020_TIDAL_HEAT_WGBS
P=WANG2020_TIDAL_HEAT_WGBS_$cmp
gzip -9 -c "$O/standardized/${P}_dmr_standardized.tsv" > "$D/${P}_dmr_standardized.tsv.gz"
cp -L "$O/manifest/${P}_manifest.json" "$D/${P}_workflow_manifest.json"
cp -L "$O/report/${P}_report.html" "$D/${P}_methylation_report.html"
cp -L "$O/dmr/${P}_methylkit_qc.tsv" "$D/${P}_dmr_qc.tsv"
cp -L "$O/annotated/${P}_annotation_qc.tsv" "$D/"
