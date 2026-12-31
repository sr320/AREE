#!/bin/bash -l
#SBATCH --job-name=aree-ref-xbMagGiga1.1
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#
# Fetch the RefSeq Magallana gigas RNA-seq bundle (rna.fna, genomic.gtf,
# tx2gene.tsv; xbMagGiga1.1, GCF_963853765.1) to group storage with
# `aree fetch-reference`, which checks every file against NCBI's MD5s and
# writes reference_provenance.json. Safe to requeue or resubmit: files whose
# MD5 still matches are reused.
#
#   sbatch --chdir=<repo> data/studies/DELORGERIL2020_POMS_BASAL/run/fetch_reference.sbatch
set -euo pipefail

DEST="${AREE_REFERENCE:-/gscratch/srlab/$USER/aree/reference}/GCF_963853765.1"
AREE_BIN="${AREE_BIN:-/gscratch/srlab/$USER/venvs/aree/bin/aree}"
mkdir -p "$DEST"
echo "== $(date -Is) fetch-reference on $(hostname), job ${SLURM_JOB_ID:-none}, $(git log --oneline -1)"
"$AREE_BIN" fetch-reference --assembly GCF_963853765.1 --dest "$DEST"
"$AREE_BIN" fetch-reference --assembly GCF_963853765.1 --dest "$DEST" --check
for f in rna.fna genomic.gtf tx2gene.tsv reference_provenance.json; do
  [[ -s "$DEST/$f" ]] || { echo "missing $DEST/$f"; exit 1; }
done
date -Is > "$DEST/REFERENCE_OK"
echo "== $(date -Is) reference ready in $DEST"
