#!/usr/bin/env bash
# WANG2020_TIDAL_HEAT_WGBS intertidal_vs_subtidal_0h (PR #122): full methylation
# workflow (FastQC, Trim Galore, Bismark prep/align/dedup/extract, coverage
# filter, limma gene-unit DMRs) on all 12 libraries.
# Launch from the study worktree ~/github/AREE-WANG2020_TIDAL_HEAT_WGBS.
# Refuses to start unless all 24 FASTQ match the ENA MD5s.
# Layout: raw, work, TMPDIR and results all on OWC-Express (APFS, no space in
# the path, so Trim Galore / Bismark are safe); genome FASTA on blue-block.
# Resume after any stop with RESUME=<session uuid> (see the .session.tsv).
set -euo pipefail
R=$HOME/aree-runs/WANG2020_TIDAL_HEAT_WGBS
OWC=/Volumes/OWC-Express/aree
[ -d "$OWC" ] || { echo "OWC-Express not mounted" >&2; exit 1; }
[ -d /Volumes/blue-block/aree ] || { echo "blue-block not mounted" >&2; exit 1; }
[ "$(basename "$PWD")" = "AREE-WANG2020_TIDAL_HEAT_WGBS" ] || { echo "launch from ~/github/AREE-WANG2020_TIDAL_HEAT_WGBS" >&2; exit 1; }
ok=$(grep -c $'\tOK\t' "$R/md5_download_2026-11-23.tsv" || true)
[ "$ok" -eq 24 ] || { echo "only $ok / 24 FASTQ verified; re-run the download first" >&2; exit 1; }

export PATH="$HOME/aree-tools/bin:$PATH"
export TMPDIR=$OWC/tmp NXF_TEMP=$OWC/tmp
WORK=$OWC/work-methylation/WANG2020_TIDAL_HEAT_WGBS
OUT=$OWC/results/methylation/WANG2020_TIDAL_HEAT_WGBS
mkdir -p "$TMPDIR" "$WORK" "$OUT"

nextflow run workflows/methylation -config config/WANG2020_TIDAL_HEAT_WGBS.config \
  -profile local,workstation \
  -work-dir "$WORK" \
  ${RESUME:+-resume "$RESUME"} \
  --outdir "$OUT" \
  --tracedir "$OUT/pipeline_info"
nextflow log | tail -1 >> "$R/run_methylation_2026-11-23.session.tsv"
