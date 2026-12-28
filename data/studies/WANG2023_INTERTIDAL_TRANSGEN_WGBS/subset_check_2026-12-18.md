# Subset check, WANG2023_INTERTIDAL_TRANSGEN_WGBS (2026-12-18)

First 1 M read pairs of SRR18245585 (F0-In-C2), taken from the start of the
file while it downloaded. Trim Galore 0.6.10 (adapter trimming only), Bismark
0.24.2 against GCF_963853765.1, `--score_min L,0,-0.6`.
Script: `~/aree-runs/WANG2023_INTERTIDAL_TRANSGEN_WGBS/directionality_subset_2026-12-18.sh` (Chlo).

## Directionality

| mode | mapping | OT | CTOT | CTOB | OB |
|---|---|---|---|---|---|
| directional | 58.8% | 294,505 | 0 | 0 | 292,967 |
| non-directional | 58.9% | 294,333 | 274 | 286 | 292,795 |

Directional library: 560 of 588,032 pairs (0.1%) on the complementary
strands, and non-directional mode maps no more pairs.

## M-bias (directional alignment)

- R2 5' end: positions 1-12 read high methylation in every context (CpG 86.4%
  at position 1, 81.3%, 68.6%, 59.8%, 48.4%, ... 11.6% at 12; CHG 86.5% at
  position 1), plateau ~10% CpG from position 13-14. Typical end-repair
  fill-in.
- R1 3' end: CHG and CHH rise from ~0.5% (positions 10-40) to ~1% at 100 and
  ~3% at 150, consistent with R1 reading into the fill-in region on short
  fragments.
- R1 position 1 low (CpG 4.6%); R2 position 150 artifact (100%, n = 204).

Overall CpG / CHG / CHH methylation by extractor settings:

| settings | CpG | CHG | CHH |
|---|---|---|---|
| none (`--mbias_only` report) | 11.0% | 2.5% | 2.7% |
| `--ignore 2 --ignore_r2 15 --ignore_3prime_r2 1` (WANG2020) | 9.8% | 0.9% | 0.9% |
| `--ignore 2 --ignore_r2 14 --ignore_3prime 15 --ignore_3prime_r2 1` | 9.5% | 0.5% | 0.5% |
| `--ignore 2 --ignore_r2 14 --ignore_3prime 25 --ignore_3prime_r2 1` | 9.5% | 0.5% | 0.5% |

Chosen: `--ignore 2 --ignore_r2 14 --ignore_3prime 15 --ignore_3prime_r2 1`.
CHH 0.5% matches the read-interior level (about 99.5% bisulfite conversion);
trimming R1's 3' end further changes nothing.
