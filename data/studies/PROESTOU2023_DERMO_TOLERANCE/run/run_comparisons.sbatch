#!/bin/bash -l
#SBATCH --job-name=aree-PROESTOU2023_DERMO_TOLERANCE
#SBATCH --account=coenv
#SBATCH --partition=cpu-g2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#
# Nextflow head job: run the six comparisons in comparisons.tsv in order
# (the primary tolerant_vs_sensitive_d8 first), each with -resume, and
# harvest each comparison's outputs into the checkout (group storage) as
# soon as it finishes. Trimming, the Salmon index and the quantification of
# all 61 libraries run once, in the first comparison; DESeq2 uses only the
# levels of each comparison (and its covariates, the fourth column), and
# later comparisons reuse the quantifications from the Nextflow cache.
# Tasks go to ckpt-all through -profile apptainer,klone. Copied from
# VENKATARAMAN2024_OA_RNASEQ (itself from BARRETT2022_HEAT_SALINITY), with a
# covariates column added.
#
#   sbatch --chdir=<repo> [--dependency=afterok:<fetch job>] \
#     data/studies/PROESTOU2023_DERMO_TOLERANCE/run/run_comparisons.sbatch [comparison_id ...]
#
# With comparison ids, runs only those (in comparisons.tsv order).
set -euo pipefail

STUDY=PROESTOU2023_DERMO_TOLERANCE
RUNDIR="data/studies/$STUDY/run"
ROOT="${AREE_NXF_ROOT:-/gscratch/scrubbed/$USER/aree}"
RAW="${AREE_RAW:-$ROOT/raw/$STUDY}"
REF="${AREE_REFERENCE:-/gscratch/srlab/$USER/aree/reference}/GCF_053477285.1"
OUT="$ROOT/results/$STUDY"
LOGS="$ROOT/runs/$STUDY"
CFGDIR="$LOGS/configs"

[[ -f "$RAW/FASTQ_OK" ]] || { echo "No $RAW/FASTQ_OK: FASTQs not verified"; exit 1; }
[[ -f "$REF/REFERENCE_OK" ]] || { echo "No $REF/REFERENCE_OK: reference bundle not verified"; exit 1; }

source "${AREE_MINIFORGE:-/gscratch/srlab/$USER/miniforge3}/etc/profile.d/conda.sh"
conda activate "${AREE_NF_ENV:-myflow}"
# The myflow env was moved from ~/miniforge3 to group storage; its launcher
# still points NXF_DIST at the old path, so name the bundled jar directly.
jar=$(ls "$CONDA_PREFIX"/share/nextflow/dist/*/nextflow-*-one.jar 2>/dev/null | tail -1)
[[ -n "$jar" ]] && export NXF_BIN="$jar"
export NXF_HOME="$ROOT/nxf-home" NXF_TEMP="$ROOT/tmp"
unset TMPDIR
export AREE_SLURM_ACCOUNT="${AREE_SLURM_ACCOUNT:-srlab}"
# Conda and Apptainer caches on group storage: scrubbed's 21-day purge
# empties a cache entry but leaves its folders, and Nextflow reuses the husk.
export AREE_CONDA_CACHEDIR="${AREE_CONDA_CACHEDIR:-/gscratch/srlab/$USER/aree/conda-cache}"
export AREE_APPTAINER_CACHEDIR="${AREE_APPTAINER_CACHEDIR:-/gscratch/srlab/$USER/aree/apptainer-cache}"
mkdir -p "$NXF_HOME" "$NXF_TEMP" "$OUT" "$CFGDIR"

# Salmon 1.10.3 fails on the annotation's gene lines (see klone.config), so
# quantify against a copy without them. Rebuilt only when missing or older
# than genomic.gtf.
GTF="$REF/genomic.gtf"; GTF_NG="$REF/genomic.no_gene_lines.gtf"
if [[ ! -s "$GTF_NG" || "$GTF" -nt "$GTF_NG" ]]; then
  grep -v 'transcript_id ""' "$GTF" > "$GTF_NG.tmp" && mv "$GTF_NG.tmp" "$GTF_NG"
fi
echo "gtf for Salmon: $GTF_NG ($(grep -vc '^#' "$GTF_NG") records; $(grep -vc '^#' "$GTF") in genomic.gtf)"

mapfile -t rows < <(tail -n +2 "$RUNDIR/comparisons.tsv")
for row in "${rows[@]}"; do
  IFS=$'\t' read -r cmp control treatment covariates <<< "$row"
  if [[ $# -gt 0 && ! " $* " =~ " $cmp " ]]; then continue; fi
  cfg="$CFGDIR/comparison_$cmp.config"
  cat > "$cfg" <<CFG
params.reads = '$RAW/SRR*_{1,2}.fastq.gz'
params.comparison_id   = '$cmp'
params.control_level   = '$control'
params.treatment_level = '$treatment'
params.covariates      = '${covariates:-}'
CFG
  echo "== $(date -Is) $cmp ($treatment vs $control; covariates: ${covariates:-none})"
  nextflow -log "$LOGS/nextflow_${cmp}_$(date +%Y%m%d_%H%M%S).log" run workflows/rnaseq \
    -config "config/$STUDY.config" \
    -c "$RUNDIR/klone.config" -c "$cfg" \
    -profile apptainer,klone -resume \
    --outdir "$OUT" --tracedir "$OUT/pipeline_info_$cmp" < /dev/null
  bash "$RUNDIR/harvest.sh" "$OUT" "$cmp"
done
echo "== $(date -Is) all requested comparisons done and harvested"
