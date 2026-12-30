#!/usr/bin/env bash
# VENKATARAMAN2022_OA_GONAD_WGBS low_ph_vs_ambient (PR #151): full methylation
# workflow (FastQC, Trim Galore with 10 bp clipping, Bismark prep/align
# (non-directional)/dedup/extract, coverage filter, limma gene-unit DMRs) on
# all 8 libraries. Launch from ~/github/AREE-VENKATARAMAN2022_OA_GONAD_WGBS.
# Refuses to start unless all 16 FASTQ match the ENA MD5s.
# Resume after any stop with RESUME=<session uuid> (see the .session.tsv).
set -euo pipefail
R=$HOME/aree-runs/VENKATARAMAN2022_OA_GONAD_WGBS
OWC=/Volumes/OWC-Express/aree
[ -d "$OWC" ] || { echo "OWC-Express not mounted" >&2; exit 1; }
[ -d /Volumes/blue-block/aree ] || { echo "blue-block not mounted" >&2; exit 1; }
[ "$(basename "$PWD")" = "AREE-VENKATARAMAN2022_OA_GONAD_WGBS" ] || { echo "launch from ~/github/AREE-VENKATARAMAN2022_OA_GONAD_WGBS" >&2; exit 1; }
ok=$(grep -c $'\tOK\t' "$R/md5_download_2026-12-03.tsv" || true)
[ "$ok" -eq 16 ] || { echo "only $ok / 16 FASTQ verified; re-run the download first" >&2; exit 1; }

export PATH="$HOME/aree-tools/bin:$PATH"
export TMPDIR=$OWC/tmp NXF_TEMP=$OWC/tmp
WORK=$OWC/work-methylation/VENKATARAMAN2022_OA_GONAD_WGBS
OUT=$OWC/results/methylation/VENKATARAMAN2022_OA_GONAD_WGBS
mkdir -p "$TMPDIR" "$WORK" "$OUT"

nextflow run workflows/methylation -config config/VENKATARAMAN2022_OA_GONAD_WGBS.config \
  -profile local,workstation \
  -work-dir "$WORK" \
  ${RESUME:+-resume "$RESUME"} \
  --outdir "$OUT" \
  --tracedir "$OUT/pipeline_info"
nextflow log | tail -1 >> "$R/run_methylation_2026-12-03.session.tsv"
