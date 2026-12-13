#!/bin/bash -l
#SBATCH --job-name=aree-ref-GCF_053477285.1
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=4:30:00
#
# Fetch the RefSeq Crassostrea virginica bundle WITH the genome FASTA
# (ASM5347728v1, GCF_053477285.1; the same reference LSU2024_HYPOX_POP was
# run against) to group storage with `aree fetch-reference --genome`, which
# checks every file against NCBI's MD5s and writes reference_provenance.json,
# then build the Bismark bisulfite index next to it in bismark/.
#
# Safe to requeue or resubmit: files whose MD5 still matches are reused, and
# the index is skipped once bismark/INDEX_OK exists.
#
#   sbatch --chdir=<repo> data/studies/VENKATARAMAN2024_OA_WGBS/run/fetch_reference.sbatch
set -euo pipefail

ACC=GCF_053477285.1
BASE="/mmfs1/gscratch/srlab/$USER/aree"
DEST="${AREE_REFERENCE:-$BASE/reference}/$ACC"
IDX="$DEST/bismark"
AREE_BIN="${AREE_BIN:-/gscratch/srlab/$USER/venvs/aree/bin/aree}"
IMG="$BASE/apptainer-images"
export APPTAINER_CACHEDIR="$BASE/apptainer-cache" APPTAINER_TMPDIR="${TMPDIR:-/tmp}"
mkdir -p "$DEST" "$IDX" "$IMG"

echo "== $(date -Is) fetch-reference on $(hostname), job ${SLURM_JOB_ID:-none}, $(git log --oneline -1)"
"$AREE_BIN" fetch-reference --assembly "$ACC" --genome --dest "$DEST"
"$AREE_BIN" fetch-reference --assembly "$ACC" --genome --dest "$DEST" --check
for f in genomic.fna genomic.gtf reference_provenance.json; do
  [[ -s "$DEST/$f" ]] || { echo "missing $DEST/$f"; exit 1; }
done
date -Is > "$DEST/REFERENCE_OK"

if [[ ! -f "$IDX/INDEX_OK" ]]; then
  echo "== $(date -Is) bismark_genome_preparation"
  [[ -f "$IMG/bismark.sif" ]] || apptainer pull "$IMG/bismark.sif" docker://quay.io/biocontainers/bismark:0.24.2--hdfd78af_0
  rm -rf "$IDX/Bisulfite_Genome"
  ln -sfn "$DEST/genomic.fna" "$IDX/genomic.fa"
  apptainer exec --bind /mmfs1 "$IMG/bismark.sif" \
    bismark_genome_preparation --bowtie2 --parallel 5 "$IDX"
  date -Is > "$IDX/INDEX_OK"
fi
echo "== $(date -Is) reference and Bismark index ready in $DEST"
