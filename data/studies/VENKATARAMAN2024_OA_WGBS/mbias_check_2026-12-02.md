# Library check, VENKATARAMAN2024_OA_WGBS (2026-12-02)

Klone job 43713624 (`run/mbias_check.sbatch`), on the first 1,000,000 read
pairs of SRR28381268 (22F: female gonad, elevated pCO2). Trim Galore 0.6.10
(default settings, 999,888 pairs kept), Bismark 0.24.2 against
GCF_053477285.1 (index built by job 43713623).

## Alignment mode

| Run | Bismark options | Unique best hit | OT / CTOT / CTOB / OB | CpG meth. |
|---|---|---|---|---|
| nondir_L06 | `--non_directional --score_min L,0,-0.6` | 582,116 (58.2%) | 144,725 / 145,808 / 145,629 / 145,954 | 12.5% |
| dir_L06 | `--score_min L,0,-0.6` | 293,471 (29.4%) | 146,154 / 0 / 0 / 147,317 | 12.8% |
| nondir_L02 | `--non_directional` (default L,0,-0.2) | 347,961 (34.8%) | 87,050 / 87,037 / 86,559 / 87,315 | 14.0% |

The libraries are **non-directional**: all four strands carry ~25% of the
alignments, and directional mode loses the two complementary strands (half
the mappable reads). The permissive `--score_min L,0,-0.6` maps two thirds
more pairs than the default, as for the other oyster WGBS studies (highly
heterozygous genomes). Chosen: `--non_directional --score_min L,0,-0.6`.

Bisulfite conversion: CHG and CHH methylation 0.4% each (nondir_L06), so
non-conversion is about 0.4%.

## M-bias (nondir_L06)

CpG methylation by read position:

- R1: 12.3-13.7% across positions 1-60, easing to 11-12% towards position
  136 as coverage falls; no 5' spike or dip.
- R2: 11.0-12.7% across positions 1-60, 9-12% beyond (lower coverage); no
  5' spike or dip.
- CHG / CHH: 0.2-0.6% at every position of both mates.

Chosen `extractor_args = '--ignore_3prime 1 --ignore_3prime_r2 1'`: nothing
at the 5' ends, one 3' base per read, as for UW2020_OA_PLOIDY_WGBS. Reads are
at most 136 bp after trimming (submitted 150 bp, as deposited).

Outputs on Klone: `/gscratch/srlab/sr320/aree/mbias/VENKATARAMAN2024_OA_WGBS/SRR28381268/`
(log `/gscratch/srlab/sr320/aree/logs/mbias_VENKATARAMAN2024_43713624.log`).
