#!/bin/bash -l
#SBATCH --job-name=aree-fetch-BARRETT2022
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#
# Fetch from ENA the FASTQ of the 25 libraries the four registered
# comparisons use (the five conditions named in run/comparisons.tsv: 50
# files, 75.7 GB of the 109.3 GB deposit), and accept each file only at the
# ENA MD5 and size in fastq_manifest.tsv. The two heat-at-15-per-mille
# treatments are in no registered comparison and are not fetched. Writes
# $RAW/FASTQ_OK when every wanted file verifies, so the run job can be
# chained with --dependency=afterok.
#
# The lab mirror on gannet did not hold this project on 2026-11-30, so files
# come from ENA over HTTPS. Runs on the checkpoint partition: a preempted
# job is requeued and starts again from the top, which is safe because every
# file is re-verified and a partial file is resumed. Retry handling follows
# UW2020_OA_PLOIDY_WGBS/run/fetch_fastq.sbatch.
#
#   sbatch --chdir=<repo> data/studies/BARRETT2022_HEAT_SALINITY/run/fetch_fastq.sbatch
set -euo pipefail

STUDY=BARRETT2022_HEAT_SALINITY
D="data/studies/$STUDY"
RAW="${AREE_RAW:-/gscratch/scrubbed/$USER/aree/raw/$STUDY}"
JOBS="${FETCH_JOBS:-8}"
mkdir -p "$RAW"
rm -f "$RAW/FASTQ_OK"

# Manifest rows of the runs whose sample-sheet condition is a control or
# treatment level of a registered comparison.
WANTED="$RAW/wanted_manifest.tsv"
awk -F'\t' '
  FILENAME == ARGV[1] { if (FNR > 1) { lv[$2] = 1; lv[$3] = 1 } next }
  FILENAME == ARGV[2] { if (FNR == 1) { for (i = 1; i <= NF; i++) { if ($i == "run_accession") r = i; if ($i == "condition") c = i } }
                        else if (lv[$c]) run[$r] = 1; next }
  FNR > 1 && run[$1]
' "$D/run/comparisons.tsv" "$D/samplesheet.tsv" "$D/fastq_manifest.tsv" > "$WANTED"
n_wanted=$(wc -l < "$WANTED")
[[ "$n_wanted" -eq 50 ]] || { echo "expected 50 wanted files, got $n_wanted"; exit 1; }

fetch_one() {
  local url="$1" md5="$2" bytes="$3" raw="$4"
  local name; name="$(basename "$url")"
  local f="$raw/$name" rc
  for attempt in $(seq 1 40); do
    if [[ -f "$f" && $(stat -c %s "$f") -eq $bytes ]]; then
      if [[ $(md5sum "$f" | cut -d' ' -f1) == "$md5" ]]; then echo "OK $name"; return 0; fi
      echo "BADMD5 $name (attempt $attempt); refetching"; rm -f "$f"
    elif [[ -f "$f" && $(stat -c %s "$f") -gt $bytes ]]; then
      echo "TOOLONG $name (attempt $attempt); refetching"; rm -f "$f"
    fi
    rc=0
    curl -sS -L --fail --retry 5 --retry-delay 30 -C - -o "$f" "${url/ftp:\/\//https://}" || rc=$?
    if [[ $rc -ne 0 ]]; then
      echo "$(date -Is) curl exit $rc $name (attempt $attempt)"
      if [[ $rc -eq 23 ]]; then df -h "$raw" | tail -1; sleep 600; else sleep 30; fi
    fi
  done
  echo "FAILED $name"; return 1
}
export -f fetch_one

echo "== $(date -Is) fetch start on $(hostname), job ${SLURM_JOB_ID:-none}, $JOBS at a time, $n_wanted files"
cut -f3,4,5 "$WANTED" \
  | xargs -P "$JOBS" -n 3 bash -c 'fetch_one "$0" "$1" "$2" "'"$RAW"'"' \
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
done < "$WANTED"
echo "== $(date -Is) verified $ok of $n files"
[[ $ok -eq $n ]] || exit 1
date -Is > "$RAW/FASTQ_OK"
