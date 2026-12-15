#!/bin/bash -l
#SBATCH --job-name=aree-fetch-VENK2024RNA
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#
# Fetch the 52 FASTQ files (26 RNA-seq runs, 74.0 GB) listed in
# fastq_manifest.tsv to scrubbed, and accept each one only at the manifest's
# ENA MD5 and size. Writes $RAW/FASTQ_OK when every file verifies, so the
# run job can be chained with --dependency=afterok.
#
# SOURCE. Each file is tried first from the lab mirror on gannet
# (docs/fastq_mirror.md); PRJNA1089235 was not mirrored when this was
# written (2026-12-02; the RNA-seq files still 404 there on 2026-12-05), so
# expect every file to fall through to ENA over HTTPS (about 5-10 MB/s from
# Klone, so 2-4 h).
#
# Runs on the checkpoint partition: a preempted job is requeued and starts
# again from the top, which is safe because every file is re-verified and a
# partial file is resumed. Retry handling follows
# VALDIVIESO2025_POMS_RS_EMSEQ/run/fetch_fastq.sbatch.
#
#   sbatch --chdir=<repo> data/studies/VENKATARAMAN2024_OA_RNASEQ/run/fetch_fastq.sbatch
set -euo pipefail

STUDY=VENKATARAMAN2024_OA_RNASEQ
MANIFEST="data/studies/$STUDY/fastq_manifest.tsv"
RAW="${AREE_RAW:-/gscratch/scrubbed/$USER/aree/raw/$STUDY}"
MIRROR="${AREE_MIRROR_URL:-https://gannet.fish.washington.edu/v1_web/aree/raw/PRJNA1089235}"
JOBS="${FETCH_JOBS:-8}"
mkdir -p "$RAW"
rm -f "$RAW/FASTQ_OK"

fetch_one() {
  local url="$1" md5="$2" bytes="$3" raw="$4" mirror="$5"
  local name; name="$(basename "$url")"
  local f="$raw/$name"
  local src rc from=mirror
  # A partial file left by an earlier run came from an unknown source.
  [[ -f "$f" && ! -f "$f.mirror" ]] && from=ena
  for attempt in $(seq 1 40); do
    if [[ -f "$f" && $(stat -c %s "$f") -eq $bytes ]]; then
      if [[ $(md5sum "$f" | cut -d' ' -f1) == "$md5" ]]; then
        rm -f "$f.mirror"; echo "OK $name"; return 0
      fi
      echo "BADMD5 $name (attempt $attempt, $from); refetching from ENA"; rm -f "$f" "$f.mirror"; from=ena
    elif [[ -f "$f" && $(stat -c %s "$f") -gt $bytes ]]; then
      echo "TOOLONG $name (attempt $attempt, $from); refetching from ENA"; rm -f "$f" "$f.mirror"; from=ena
    fi
    if [[ $from == mirror ]]; then src="$mirror/$name"; touch "$f.mirror"; else src="${url/ftp:\/\//https://}"; fi
    rc=0
    curl -sS -L --fail --retry 5 --retry-delay 30 -C - -o "$f" "$src" || rc=$?
    if [[ $rc -ne 0 ]]; then
      echo "$(date -Is) curl exit $rc $name (attempt $attempt, $from)"
      if [[ $rc -eq 23 ]]; then
        df -h "$raw" | tail -1
        sleep 600
      elif [[ $rc -eq 22 && $from == mirror ]]; then
        rm -f "$f" "$f.mirror"; from=ena
      else
        sleep 30
      fi
    fi
  done
  echo "FAILED $name"; return 1
}
export -f fetch_one

echo "== $(date -Is) fetch start on $(hostname), job ${SLURM_JOB_ID:-none}, $JOBS at a time"
tail -n +2 "$MANIFEST" | cut -f3,4,5 \
  | xargs -P "$JOBS" -n 3 bash -c 'fetch_one "$0" "$1" "$2" "'"$RAW"'" "'"$MIRROR"'"' \
  || echo "some files failed; verifying what is on disk"

n=0; ok=0
while IFS=$'\t' read -r run mate url md5 bytes source; do
  n=$((n + 1))
  f="$RAW/$(basename "$url")"
  if [[ -f "$f" && $(stat -c %s "$f") -eq $bytes && $(md5sum "$f" | cut -d' ' -f1) == "$md5" ]]; then
    ok=$((ok + 1))
  else
    echo "NOT VERIFIED $(basename "$f")"
  fi
done < <(tail -n +2 "$MANIFEST")
echo "== $(date -Is) verified $ok of $n files"
[[ $ok -eq $n ]] || exit 1
date -Is > "$RAW/FASTQ_OK"
