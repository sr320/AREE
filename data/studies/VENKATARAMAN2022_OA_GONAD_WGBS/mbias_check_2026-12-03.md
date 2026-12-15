# VENKATARAMAN2022_OA_GONAD_WGBS: subset check, 2026-12-03

Run before the full alignment to settle the library type, trimming and
M-bias settings in `config/VENKATARAMAN2022_OA_GONAD_WGBS.config`.

**Input:** the first 1,000,000 read pairs of SRR18052418 (zr3616_8, ambient),
streamed from ENA.

**Tools:** Trim Galore 0.6.10 and Bismark 0.24.2 (native, `~/aree-tools`),
using the GCF_963853765.1 Bismark index.

**Script:** `~/aree-runs/VENKATARAMAN2022_OA_GONAD_WGBS/directionality_subset_2026-12-03.sh`
(not committed).

## Trimming

As in the paper, 10 bp was clipped from both ends of both reads:

```
trim_galore --paired --clip_R1 10 --clip_R2 10 --three_prime_clip_R1 10 --three_prime_clip_R2 10
```

989,165 pairs passed trimming. The Zymo-Seq WGBS kit (D5465) adds adapters
after bisulfite conversion, so the read ends carry random-priming bias.

## Directionality

Both runs used Bismark `--score_min L,0,-0.6`, the permissive setting AREE
uses for *M. gigas*.

| Mode | Unique pairs | Mapping efficiency | OT | CTOT | CTOB | OB | CpG | CHG | CHH |
|---|---|---|---|---|---|---|---|---|---|
| directional | 297,643 | 30.1% | 148,535 | 0 (not searched) | 0 (not searched) | 149,108 | 12.1% | 1.3% | 2.8% |
| `--non_directional` | 579,968 | 58.6% | 145,389 | 143,904 | 144,730 | 145,945 | 11.5% | 0.5% | 0.6% |

**The libraries are non-directional.** All four strands carry about 25% of the
unique pairs each, and directional mode loses half the data.

The paper also aligned with `--non_directional`. In directional mode, CHH
methylation reads 2.8%; that is mis-assigned complementary-strand reads, not
poor conversion. In non-directional mode CHH is 0.6%, so conversion was good.

## M-bias (CpG, non-directional, after clipping)

After clipping, the maximum read length is 115.

| Position | R1 | R2 |
|---|---|---|
| 1 | 11.8% | **9.3%** |
| 2 | 11.8% | 10.7% |
| 3 | 12.1% | 10.5% |
| 4 | 12.0% | 10.3% |
| 5–111 | ~11–12% | ~10–11% |
| 112 | 11.1% | 11.1% |
| 113 | 10.7% | 11.3% |
| 114 | 10.6% | 13.8% |
| 115 | 11.2% | 10.6% |

- **R1** is flat.
- **R2 position 1** reads about 1.2 points low, so it is dropped (`--ignore_r2 1`).
- **R2 position 114** is a single high value at the read end, where few reads are long enough to cover it. It is not trimmed.

The R1/R2 offset of about 1 point is typical of these kits. It is the same
for every library, so it does not bias a between-group test.

## Speed

Non-directional alignment of the 989k pairs took 7 min 9 s with
`--multicore 3`, about 8.3 M pairs/h. All 1,384 M pairs therefore need about
7 days on Chlo, one library at a time.

## Settings carried into the run

```
trim_galore_args   = '--2colour 20 --clip_R1 10 --clip_R2 10 --three_prime_clip_R1 10 --three_prime_clip_R2 10'
bismark_align_args = '--non_directional --score_min L,0,-0.6'
extractor_args     = '--ignore_r2 1'
```

`--2colour 20` was added for NovaSeq poly-G tails, which the authors trimmed
in a separate pass. The subset test was run without it.
