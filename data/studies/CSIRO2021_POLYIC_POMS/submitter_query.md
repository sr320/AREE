# What to ask the CSIRO submitter of PRJNA1329333

AREE registered this BioProject as `CSIRO2021_POLYIC_POMS` on 2026-12-28 and
parked it: the reads are public, but nothing in the deposit says which library
belongs to which experimental arm, and no publication exists. Four questions
would unblock a full reanalysis. None of them asks for data that is not already
public.

Context to give them: the 16 libraries are deposited as `cg_01`-`cg_16`
(BioSamples SAMN51426768-SAMN51426783), and ENA kept the original file names in
`run_alias`, so each library can also be named by the submitter's own number:

| Library | Submitter file | Run |
|---|---|---|
| `cg_01` | `AB-cg-1`  | SRR35427318 |
| `cg_02` | `AB-cg-2`  | SRR35427317 |
| `cg_03` | `AB-cg-3`  | SRR35427310 |
| `cg_04` | `AB-cg-4`  | SRR35427309 |
| `cg_05` | `AB-cg-9`  | SRR35427308 |
| `cg_06` | `AB-cg-10` | SRR35427307 |
| `cg_07` | `AB-cg-11` | SRR35427306 |
| `cg_08` | `AB-cg-12` | SRR35427305 |
| `cg_09` | `AB-cg-25` | SRR35427304 |
| `cg_10` | `AB-cg-26` | SRR35427303 |
| `cg_11` | `AB-cg-27` | SRR35427316 |
| `cg_12` | `AB-cg-28` | SRR35427315 |
| `cg_13` | `AB-cg-33` | SRR35427314 |
| `cg_14` | `AB-cg-34` | SRR35427313 |
| `cg_15` | `AB-cg-35` | SRR35427312 |
| `cg_16` | `AB-cg-36` | SRR35427311 |

## The questions

1. **Which arm is each library?** The BioProject describes poly(I:C) baths given
   once or twice, and MgCl2-anaesthetised controls treated once or twice. A
   two-column table (library, arm) is all that is needed. The numbering above
   falls in four blocks of four, which looks like the four arms, but AREE does
   not assign arms from a numbering pattern.

2. **What is in each pool, and what was the unit of treatment?** How many spat
   per library, and were the pools taken from separate tanks or baskets, or
   subdivided from one container per arm? If one container per arm was split
   into four libraries, the libraries are not independent replicates of the
   treatment, and the standard errors from them would be too small to combine
   with other studies. (AREE has had to fail two registered studies for exactly
   this.) If treatment was applied per tank, the tank ID per library is what is
   needed, and the analysis is fitted on tanks.

3. **When were the sequenced animals sampled**, relative to the poly(I:C) bath
   and to the OsHV-1 water transfer? And what were the bath concentration and
   duration, and the interval between bath and challenge? These are recorded as
   unknown rather than guessed, which currently makes the study's effect sizes
   non-comparable with other pathogen-challenge studies.

4. **Was survival (or viral load) scored for the animals these libraries came
   from?** The BioProject reports a survival difference between the two control
   arms. If survival was measured for the primed cohorts too, this study
   registers as disease-resistance evidence rather than an immune-response
   contrast, which is a materially stronger classification. If it was not, AREE
   keeps the weaker one.

## What AREE would do with the answers

Commit the arm table as `design.tsv` beside this file with its source recorded,
regenerate the sample sheet from it (`aree fetch-samplesheet --design-table`),
pre-screen replication on a subsample before downloading the 28.8 GB of reads,
reanalyse against GCF_963853765.1, and publish the standardized results with
full provenance. Everything AREE produces is public and the deposit is credited.
