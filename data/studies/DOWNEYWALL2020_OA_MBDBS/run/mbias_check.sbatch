#!/bin/bash -l
#SBATCH --job-name=aree-mbias-DOWNEYWALL2020_MBDBS
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=4:30:00
#
# Library check on the first 1,000,000 read pairs of one library, before the
# full run, to settle three settings in klone.config:
#
#   1. directional vs --non_directional alignment. The DNA was MBD-enriched
#      (MethylMiner) by the authors, then bisulfite-converted and made into
#      libraries by Zymo Research; the kit is not named in the paper, so
#      both modes are aligned and the four-strand split decides
#      (VENKATARAMAN2024_OA_WGBS and UW2020_OA_PLOIDY_WGBS, also Zymo, were
#      non-directional).
#   2. --score_min: the permissive L,0,-0.6 used for the other oyster WGBS
#      studies, against the default L,0,-0.2.
#   3. extractor_args, from the M-bias of the non-directional alignment.
#
# Needs the reference job (fetch_reference.sbatch) to have finished: chain
# with --dependency=afterok. Everything is written to group storage. A
# requeued job skips the steps whose outputs exist.
#
#   sbatch --chdir=<repo> [--dependency=afterok:<ref job>] \
#     data/studies/DOWNEYWALL2020_OA_MBDBS/run/mbias_check.sbatch [RUN]
set -euo pipefail

STUDY=DOWNEYWALL2020_OA_MBDBS
RUN="${1:-SRR10609401}"   # AE17_17203: control day 80, 58 M pairs (median depth)
PAIRS=1000000
MANIFEST="$(realpath "data/studies/$STUDY/fastq_manifest.tsv")"
BASE="/mmfs1/gscratch/srlab/$USER/aree"
IDX="$BASE/reference/GCF_053477285.1/bismark"
OUT="$BASE/mbias/$STUDY/$RUN"
IMG="$BASE/apptainer-images"
# Verified full FASTQs from fetch_fastq.sbatch, read in place of ENA when
# present: on 2026-12-09 and 2026-12-30 the ENA stream returned HTTP 503
# partway and this job stopped with a short subset.
RAW="${AREE_RAW:-$BASE/raw/$STUDY}"
export APPTAINER_CACHEDIR="$BASE/apptainer-cache" APPTAINER_TMPDIR="${TMPDIR:-/tmp}"
[[ -f "$IDX/INDEX_OK" ]] || { echo "no Bismark index at $IDX: run fetch_reference.sbatch first"; exit 1; }
mkdir -p "$OUT" "$IMG" "$APPTAINER_CACHEDIR"
cd "$OUT"

pull() { [[ -f "$IMG/$1.sif" ]] || apptainer pull "$IMG/$1.sif" "docker://quay.io/biocontainers/$2"; }
pull bismark     bismark:0.24.2--hdfd78af_0
pull trim-galore trim-galore:0.6.10--hdfd78af_0
run() { local img="$1"; shift; apptainer exec --bind /mmfs1 "$IMG/$img.sif" "$@"; }

for m in 1 2; do
  f="${RUN}_sub_$m.fastq.gz"
  if [[ ! -s "$f" ]]; then
    url=$(awk -F'\t' -v r="$RUN" -v m="$m" '$1==r && $2==m {print $3}' "$MANIFEST")
    [[ -n "$url" ]] || { echo "no manifest URL for $RUN mate $m"; exit 1; }
    local_fq="$RAW/$(basename "$url")"
    # head closes the pipe once it has its lines; zcat or curl then exits
    # non-zero. The local file is used only once the fetch has verified it.
    if [[ -f "$RAW/FASTQ_OK" && -s "$local_fq" ]]; then
      echo "== $(date -Is) subset $RUN mate $m, first $PAIRS pairs, from $local_fq"
      (zcat "$local_fq" 2>/dev/null || true) \
        | head -n $((PAIRS * 4)) | gzip > "$f.tmp" || true
    else
      echo "== $(date -Is) subset $RUN mate $m, first $PAIRS pairs, from ENA"
      (curl -sS -L --fail "${url/ftp:\/\//https://}" || true) | zcat 2>/dev/null \
        | head -n $((PAIRS * 4)) | gzip > "$f.tmp" || true
    fi
    [[ $(zcat "$f.tmp" | wc -l) -eq $((PAIRS * 4)) ]] || { echo "subset of mate $m is short"; exit 1; }
    mv "$f.tmp" "$f"
  fi
done

echo "== $(date -Is) trim_galore"
[[ -s "${RUN}_sub_1_val_1.fq.gz" ]] || run trim-galore trim_galore --paired --cores 4 "${RUN}_sub_1.fastq.gz" "${RUN}_sub_2.fastq.gz"

# The Bismark image has no samtools, so Bismark writes SAM (.sam.gz) and must
# run without --multicore (merging its per-core outputs needs samtools).
align() {
  local tag="$1"; shift
  mkdir -p "$tag"
  local rep="$tag/${RUN}_sub_1_val_1_bismark_bt2_PE_report.txt"
  if [[ ! -s "$rep" ]]; then
    echo "== $(date -Is) bismark $tag: $*"
    rm -rf "$tag/tmp"
    run bismark bismark --genome "$IDX" "$@" -p 10 --temp_dir "$OUT/$tag/tmp" -o "$tag" \
      -1 "${RUN}_sub_1_val_1.fq.gz" -2 "${RUN}_sub_2_val_2.fq.gz"
  fi
  echo "-- $tag"
  grep -E "Sequence pairs analysed|unique best hit|Mapping efficiency|C methylated in|^CT/GA/CT|^GA/CT/CT|^GA/CT/GA|^CT/GA/GA" "$rep"
}
align nondir_L06 --non_directional --score_min L,0,-0.6
align dir_L06    --score_min L,0,-0.6
align nondir_L02 --non_directional

echo "== $(date -Is) M-bias (non-directional, L,0,-0.6)"
# The extractor refuses to start without samtools, so it runs from the
# pinned conda environment the workflow's chunked-alignment task declares
# (modules/methylation/bismark_chunked.nf), built once on group storage.
ENVDIR="$BASE/conda-envs/bismark-0.24.2"
source "${AREE_MINIFORGE:-/gscratch/srlab/$USER/miniforge3}/etc/profile.d/conda.sh"
[[ -x "$ENVDIR/bin/samtools" ]] || conda create -y -q -p "$ENVDIR" -c conda-forge -c bioconda \
  bismark=0.24.2 trim-galore=0.6.10 samtools=1.18 pigz=2.8
conda activate "$ENVDIR"
cd nondir_L06
bismark_methylation_extractor --paired-end --mbias_only --multicore 4 "${RUN}_sub_1_val_1_bismark_bt2_pe.sam.gz"
echo "== $(date -Is) done: $OUT/nondir_L06/${RUN}_sub_1_val_1_bismark_bt2_pe.M-bias.txt"
