#!/bin/bash
#SBATCH --job-name=valdiv-geno-pileup
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --requeue
#SBATCH --array=1-20
#SBATCH --output=/gscratch/srlab/sr320/aree/genocheck/VALDIVIESO2025/logs/pileup_%A_%a.log
# One task per (chromosome, strand set): 10 chromosomes x {CT, GA}.
set -euo pipefail
D=/gscratch/srlab/sr320/aree/genocheck/VALDIVIESO2025
S=/gscratch/scrubbed/sr320/aree/genocheck/VALDIVIESO2025
E=/gscratch/srlab/sr320/aree/conda-cache/env-66cadbe130ad0f0d8d8853b7579d0c54
export PATH=$E/bin:$PATH   # the conda env Nextflow built for the run (bismark, trim_galore, samtools 1.18)
FA=/gscratch/srlab/sr320/aree/reference/GCF_963853765.1/bismark/genomic.fa
PY=/gscratch/srlab/sr320/venvs/aree/bin/python
i=$((SLURM_ARRAY_TASK_ID-1))
chrom=$(sed -n "$((i/2+1))p" $D/chroms.txt); mode=$([ $((i%2)) -eq 0 ] && echo CT || echo GA)
out=$D/pairs/${chrom}.${mode}.npz
[ -s $out ] && { echo "done already"; exit 0; }
mkdir -p $D/pairs
cut -f1 $D/samples.tsv | tail -n +2 | sed "s|.*|$S/&.$mode.bam|" > $S/bams.$mode.txt
echo "== $chrom $mode $(date)"
set +o pipefail
samtools mpileup -f $FA -r $chrom -q 20 -Q 20 -B \
    --ff UNMAP,SECONDARY,QCFAIL,DUP -b $S/bams.$mode.txt 2>/dev/null \
  | $PY $D/geno_pairs.py --mode $mode --n-samples 40 --out $out.tmp.npz
set -o pipefail
mv $out.tmp.npz $out
echo "== done $(date)"
