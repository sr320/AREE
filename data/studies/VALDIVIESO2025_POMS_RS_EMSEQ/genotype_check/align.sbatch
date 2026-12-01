#!/bin/bash
#SBATCH --job-name=valdiv-geno-align
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --cpus-per-task=12
#SBATCH --mem=40G
#SBATCH --time=4:00:00
#SBATCH --requeue
#SBATCH --array=1-40
#SBATCH --output=/gscratch/srlab/sr320/aree/genocheck/VALDIVIESO2025/logs/align_%A_%a.log
# Genotype check for VALDIVIESO2025_POMS_RS_EMSEQ (code-21 question).
# Streams the first NPAIRS read pairs of one library from the gannet mirror,
# trims (Trim Galore), aligns (Bismark, --score_min L,0,-0.6, as in the run),
# deduplicates, and splits the BAM by Bismark's XG tag:
#   CT = original top strand (top-strand C may read T; A and G are faithful)
#   GA = original bottom strand (top-strand G may read A; C and T are faithful)
set -euo pipefail
D=/gscratch/srlab/sr320/aree/genocheck/VALDIVIESO2025
S=/gscratch/scrubbed/sr320/aree/genocheck/VALDIVIESO2025
E=/gscratch/srlab/sr320/aree/conda-cache/env-66cadbe130ad0f0d8d8853b7579d0c54
export PATH=$E/bin:$PATH   # the conda env Nextflow built for the run (bismark, trim_galore, samtools 1.18)
G=/gscratch/srlab/sr320/aree/reference/GCF_963853765.1/bismark
URL=https://gannet.fish.washington.edu/v1_web/aree/raw/PRJEB81880
N=${NPAIRS:-10000000}
run=$(awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' $D/samples.tsv)
mkdir -p $S
if [ -s $S/$run.CT.bam.bai ] && [ -s $S/$run.GA.bam.bai ]; then echo "$run already done"; exit 0; fi
echo "== $run $(hostname) $(date) N=$N"
W=$S/tmp_$run; rm -rf $W; mkdir -p $W; cd $W
for m in 1 2; do
  set +o pipefail
  curl -sS --retry 5 $URL/${run}_$m.fastq.gz | gzip -dc 2>/dev/null | head -n $((N*4)) | gzip -1 > r$m.fq.gz
  set -o pipefail
  n=$(( $(gzip -dc r$m.fq.gz | wc -l) / 4 ))
  [ "$n" -eq "$N" ] || { echo "mate $m has $n pairs, expected $N" >&2; exit 1; }
done
trim_galore --paired --cores 4 r1.fq.gz r2.fq.gz > trim.log 2>&1
rm r1.fq.gz r2.fq.gz
bismark --genome $G -1 r1_val_1.fq.gz -2 r2_val_2.fq.gz --bowtie2 --multicore 4 --score_min L,0,-0.6 -o . > bismark.log 2>&1
deduplicate_bismark -p --bam r1_val_1_bismark_bt2_pe.bam > dedup.log 2>&1
for xg in CT GA; do
  sh -c "samtools view -h r1_val_1_bismark_bt2_pe.deduplicated.bam | awk -v t='XG:Z:$xg' '/^@/ || index(\$0, t)' | samtools sort -@ 4 -m 1G -o $S/$run.$xg.bam - && samtools index $S/$run.$xg.bam"
done
cp r1_val_1_bismark_bt2_PE_report.txt $D/reports/$run.bismark_report.txt
cp r1_val_1_bismark_bt2_pe.deduplication_report.txt $D/reports/$run.dedup_report.txt
cd $S && rm -rf $W
echo "== done $(date)"
