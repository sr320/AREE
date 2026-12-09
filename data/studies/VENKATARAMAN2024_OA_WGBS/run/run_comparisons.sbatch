#!/bin/bash -l
#SBATCH --job-name=aree-VENKATARAMAN2024_OA_WGBS
#SBATCH --account=coenv
#SBATCH --partition=cpu-g2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=4-00:00:00
#
# Nextflow head job: run the comparisons in comparisons.tsv in order (female
# gonad first, then male sperm; the two share no libraries), and harvest
# each comparison's outputs into the checkout (group storage) as soon as it
# finishes. Tasks go to ckpt-all through -profile apptainer,klone.
#
#   sbatch --chdir=<repo> --output=<runs dir>/run_%j.log \
#     [--dependency=afterok:<fetch job>] \
#     data/studies/VENKATARAMAN2024_OA_WGBS/run/run_comparisons.sbatch [comparison_id ...]
#
# With comparison ids, runs only those (in comparisons.tsv order).
#
# Per-CpG methylKit sensitivity run (not registered, not harmonized): set
#   AREE_COMPARISONS=data/studies/VENKATARAMAN2024_OA_WGBS/run/comparisons_cpg.tsv
#   AREE_EXTRA_CONFIG=data/studies/VENKATARAMAN2024_OA_WGBS/run/klone_cpg_methylkit.config
# (sbatch --export=ALL,...). See klone_cpg_methylkit.config.
set -euo pipefail

STUDY=VENKATARAMAN2024_OA_WGBS
RUNDIR="data/studies/$STUDY/run"
COMPARISONS="${AREE_COMPARISONS:-$RUNDIR/comparisons.tsv}"
EXTRA_CONFIG="${AREE_EXTRA_CONFIG:-}"
[[ -z "$EXTRA_CONFIG" || -f "$EXTRA_CONFIG" ]] || { echo "No $EXTRA_CONFIG"; exit 1; }
ROOT="${AREE_NXF_ROOT:-/gscratch/scrubbed/$USER/aree}"
RAW="${AREE_RAW:-$ROOT/raw/$STUDY}"
OUT="$ROOT/results/$STUDY"
LOGS="$ROOT/runs/$STUDY"
CFGDIR="$LOGS/configs"

[[ -f "$RAW/FASTQ_OK" ]] || { echo "No $RAW/FASTQ_OK: FASTQs not verified"; exit 1; }
grep -Eq '^[[:space:]]*extractor_args[[:space:]]*=' "$RUNDIR/klone.config" \
  || { echo "extractor_args is not set in $RUNDIR/klone.config: check M-bias first"; exit 1; }

source "${AREE_MINIFORGE:-/gscratch/srlab/$USER/miniforge3}/etc/profile.d/conda.sh"
conda activate "${AREE_NF_ENV:-myflow}"
# The myflow env was moved from ~/miniforge3 to group storage; its launcher
# still points NXF_DIST at the old path, so name the bundled jar directly.
jar=$(ls "$CONDA_PREFIX"/share/nextflow/dist/*/nextflow-*-one.jar 2>/dev/null | tail -1)
[[ -n "$jar" ]] && export NXF_BIN="$jar"
export NXF_HOME="$ROOT/nxf-home" NXF_TEMP="$ROOT/tmp"
unset TMPDIR
export AREE_SLURM_ACCOUNT="${AREE_SLURM_ACCOUNT:-srlab}"
# Conda env for the chunk tasks on group storage: scrubbed's 21-day purge
# empties an env but leaves its folders, and Nextflow then reuses the husk
# ("trim_galore: command not found", VALDIVIESO2025 job 43548501).
export AREE_CONDA_CACHEDIR="${AREE_CONDA_CACHEDIR:-/gscratch/srlab/$USER/aree/conda-cache}"
# Work dir (chunk BAMs, deduplicated BAMs: ~450 GB for the female comparison)
# on group storage: scrubbed as a whole was 99% full on 2026-12-03 (2.7 TB
# free across all users) and threw write errors during the FASTQ download.
# Reads stay on scrubbed. Clear this dir after each comparison is harvested.
export AREE_WORKDIR="${AREE_WORKDIR:-/gscratch/srlab/$USER/aree/work-$STUDY}"
mkdir -p "$NXF_HOME" "$NXF_TEMP" "$OUT" "$CFGDIR" "$AREE_WORKDIR"
echo "== $(date -Is) work dir $AREE_WORKDIR; comparisons $COMPARISONS; extra config ${EXTRA_CONFIG:-none}"

mapfile -t rows < <(tail -n +2 "$COMPARISONS")
for row in "${rows[@]}"; do
  IFS=$'\t' read -r cmp sheet <<< "$row"
  if [[ $# -gt 0 && ! " $* " =~ " $cmp " ]]; then continue; fi
  # One directory of symlinks per comparison, holding only its own libraries
  # (the runs in its methylKit sheet), for the plain SRR*_{1,2} glob.
  cd_="$ROOT/raw/${STUDY}_$cmp"
  mkdir -p "$cd_"
  tail -n +2 "$sheet" | cut -d, -f1 | while read -r run; do
    for m in 1 2; do ln -sfn "$RAW/${run}_$m.fastq.gz" "$cd_/${run}_$m.fastq.gz"; done
  done
  cfg="$CFGDIR/comparison_$cmp.config"
  cat > "$cfg" <<CFG
params.reads = '$cd_/SRR*_{1,2}.fastq.gz'
params.methylation.comparison_id = '$cmp'
params.methylation.sample_sheet  = '$sheet'
CFG
  echo "== $(date -Is) $cmp"
  nextflow -log "$LOGS/nextflow_${cmp}_$(date +%Y%m%d_%H%M%S).log" run workflows/methylation \
    -config "config/$STUDY.config" \
    -c "$RUNDIR/klone.config" ${EXTRA_CONFIG:+-c "$EXTRA_CONFIG"} -c "$cfg" \
    -profile apptainer,klone -resume \
    --outdir "$OUT" --tracedir "$OUT/pipeline_info_$cmp" < /dev/null
  bash "$RUNDIR/harvest.sh" "$OUT" "$cmp"
done
echo "== $(date -Is) all requested comparisons done and harvested"
