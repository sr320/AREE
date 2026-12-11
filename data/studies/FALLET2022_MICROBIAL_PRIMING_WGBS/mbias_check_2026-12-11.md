# FALLET2022_MICROBIAL_PRIMING_WGBS: subset check, 2026-12-11

Run before the full alignment to settle the library type and M-bias settings
in `config/FALLET2022_MICROBIAL_PRIMING_WGBS.config`.

**Input:** the first 1,000,000 read pairs of SRR11244958 (F11_EMP_F1_H0_C_1,
control), read from the start of the file while it downloaded.

**Tools:** Trim Galore 0.6.10 and Bismark 0.24.2 (native, `~/aree-tools`),
using the GCF_963853765.1 Bismark index.

**Script:** `~/aree-runs/FALLET2022_MICROBIAL_PRIMING_WGBS/directionality_subset_2026-12-11.sh`
(not committed).

## Trimming

Adapter trimming only, with no fixed clipping, so the raw M-bias is visible.
Adapters were found in 42.5% of R1 and 50.9% of R2; 0.14% of pairs fell
below 20 bp. The paper does not name the library kit (Genome Quebec, HiSeq X,
2 x 150 bp).

## Directionality

Both runs used Bismark `--score_min L,0,-0.6`.

| Mode | Pairs | Mapping efficiency | OT | CTOT | CTOB | OB | CpG | CHG | CHH |
|---|---|---|---|---|---|---|---|---|---|
| directional | 998,555 | 58.3% | 290,349 | 0 (not searched) | 0 (not searched) | 291,546 | 11.3% | 0.9% | 0.9% |
| `--non_directional` | 998,555 | 58.3% | 290,317 | 101 | 92 | 291,502 | 11.3% | 0.9% | 1.0% |

**The libraries are directional.** Non-directional mode maps no more pairs
and puts 0.03% of them on the complementary strands, so the default
directional mode is used. CHH 0.9% means conversion was good.

## M-bias (CpG, directional, adapter-trimmed only)

Mid-read (positions 30-120) means: R1 11.4%, R2 11.2%.

| Position | R1 | R2 |
|---|---|---|
| 1 | **13.7%** | **2.7%** |
| 2 | **12.7%** | **3.8%** |
| 3 | 12.0% | **9.8%** |
| 4 | 11.9% | 10.5% |
| 5-150 | ~11-12% | ~10.5-11.5% |
| 151 | 11.3% | **100% (374 calls)** |

- **R1** positions 1-2 read high, so they are dropped (`--ignore 2`).
- **R2** positions 1-3 read low, the end-repair signature of libraries made
  by fragmenting and repairing before conversion; dropped (`--ignore_r2 3`).
- **R2 position 151** has few calls and reads 100%, so the last base is
  dropped (`--ignore_3prime_r2 1`).

## Speed

Directional alignment of 998,555 pairs took 6 min 17 s with
`--multicore 3`, about 9.5 M pairs/h; non-directional took 9 min 22 s. The
VENKATARAMAN2022 run aligned about 1.5 times faster than its subset test,
so the 12 libraries (1,534 M pairs) should need about 4-5 days on Chlo.

## Settings carried into the run

```
bismark_align_args = '--score_min L,0,-0.6'
extractor_args     = '--ignore 2 --ignore_r2 3 --ignore_3prime_r2 1'
```
