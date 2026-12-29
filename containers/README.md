# AREE container strategy

STATUS: documentation only for the workflow images below; none of them has been
built or pushed as part of this build. This describes the *intended* strategy so a lab
with real data and a container registry can make the scaffolds runnable.

The exception is the **Ask AREE chat service** image, `containers/chat/Dockerfile`.
It is real: CI builds it and checks that it starts, and `.github/workflows/chat-deploy.yml`
deploys it to Cloud Run (docs/ask_aree.md#deploy-to-cloud-run).

## Approach

Each Nextflow process in `modules/<assay>/*.nf` declares a `container`
directive pointing at a versioned public image (mostly existing
`biocontainers`/`quay.io/biocontainers` or `bioconductor` images so nothing
bespoke needs to be built for standard steps). Where AREE-specific glue code
runs (e.g. schema-conformant TSV emission, manifest writing), the process uses
a small shared AREE utility image instead of installing ad hoc packages inline.

This repository does **not** vendor Dockerfiles for third-party tools — it
references existing, versioned upstream images by tag. This keeps the
scaffold honest: we are declaring *which* image a step is designed to run in,
not asserting that we built/tested it here.

## Declared images by workflow

### RNA-seq (`workflows/rnaseq/`, `modules/rnaseq/`)

| Step | Image |
|---|---|
| FastQC | `quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0` |
| fastp | `quay.io/biocontainers/fastp:0.23.4--h5f740d0_0` |
| Salmon (pseudoalignment, quant, viral read QC) | `combinelab/salmon:1.10.3` |
| Sample QC / MultiQC | `quay.io/biocontainers/multiqc:1.21--pyhdfd78af_0` |
| DESeq2 differential expression (DESeq2 + tximport + jsonlite) | `quay.io/biocontainers/bioconductor-isoformswitchanalyzer:2.12.0--r45hd2fad28_0` |
| Standardize output (Python, pandas) | `quay.io/biocontainers/pandas:2.2.1` |
| Manifest / viral summary (Python, stdlib only) | `quay.io/biocontainers/python:3.12.12` |
| Report render (Quarto + R: ggplot2, jsonlite, knitr) | `rocker/verse:4.5.2` |

No biocontainer packages DESeq2 and tximport alone (the Klone study overrides
used a conda environment for that reason). The IsoformSwitchAnalyzeR image
depends on both: DESeq2 1.50.2 through DEXSeq, tximport 1.38.2, and jsonlite
through tximeta (tximport reads Salmon bootstrap replicates with it), on
R 4.5.3, the same DESeq2 and tximport versions the conda override pinned. It
is large (2.7 GB) because it carries the rest of IsoformSwitchAnalyzeR too.

The whole RNA-seq workflow ran with `-profile docker` (colima, amd64 under
emulation) in December 2026: the processed-results demo, CI's three raw
fixtures as stub runs, and a real (non-stub) raw run of every step, FastQC
through the report, on six simulated paired-end libraries made for the check
(not in the repository; CI's raw fixtures hold one 8-bp read per file, which
fastp filters out, so they work only as stubs). DESeq2 recovered the
simulated four-fold changes. The same real raw run passed under Apptainer
(see "Apptainer / Singularity" below).

### Methylation / WGBS / EM-seq (`workflows/methylation/`, `modules/methylation/`)

| Step | Image |
|---|---|
| FastQC | `quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0` |
| Trim Galore | `quay.io/biocontainers/trim-galore:0.6.10--hdfd78af_0` |
| Bismark (genome prep, align, dedup, extractor, coverage filter, chunk merge) | `quay.io/biocontainers/bismark:0.24.2--hdfd78af_0` |
| Chunked trim + align (`TRIM_ALIGN_CHUNK`) | pinned conda env (Bismark 0.24.2, Trim Galore 0.6.10, samtools 1.18) |
| methylKit DML/DMR + region annotation | `quay.io/biocontainers/bioconductor-methylkit:1.36.0--r45ha27e39d_0` |
| Pooled-tiles DMR (`limma` / `DSS`) | `quay.io/biocontainers/bioconductor-dss:2.58.0--r45h01b2380_0` |
| Standardize / manifest (Python) | `quay.io/biocontainers/python:3.12.12` |
| Report render (Quarto/R) | `rocker/verse:4.5.2` |

### Proteomics (`workflows/proteomics/`, `modules/proteomics/`)

| Step | Image |
|---|---|
| Harmonize input / normalize / missingness / ID translation / standardize / manifest (Python, pandas + numpy) | `quay.io/biocontainers/pandas:2.2.1` |
| Differential abundance (R, limma + jsonlite) | `quay.io/biocontainers/bioconductor-dss:2.58.0--r45h01b2380_0` |
| Report render (Quarto + R: dplyr, ggplot2, jsonlite, knitr) | `rocker/verse:4.5.2` |

The proteomics manifest step imports pandas, so it uses the pandas image
rather than the stdlib Python one. The whole workflow ran with
`-profile docker` in December 2026, on the processed-results demo and on CI's
spectral-count raw fixture (`check_proteomics_raw_smoke.py` passes), and the
raw fixture run passed under Apptainer too (see below).

### Metabolomics (`workflows/metabolomics/`, `modules/metabolomics/`)

| Step | Image |
|---|---|
| Feature table intake / annotation confidence / QC / normalization / pathway mapping / standardize (Python, pandas + numpy) | `quay.io/biocontainers/pandas:2.2.1` |
| Manifest (Python, stdlib only) | `quay.io/biocontainers/python:3.12.12` |
| Differential abundance (R, limma + jsonlite) | `quay.io/biocontainers/bioconductor-dss:2.58.0--r45h01b2380_0` |
| Report render (Quarto + R: dplyr, ggplot2, jsonlite, knitr) | `rocker/verse:4.5.2` |

These replaced `python:3.11-slim` (no pandas or numpy, and no `ps`, which
Nextflow needs to collect task metrics), `bioconductor_docker:RELEASE_3_18`
and the quarto image (no R). Each image was checked in December 2026 to
contain the packages its step loads; the same images already run the
methylation workflow and the RNA-seq study overrides on Klone. The whole
metabolomics workflow (raw mode, CI's targeted-panel fixture) ran end to end
with `-profile docker` (colima, amd64 images under emulation) in December
2026, and again under Apptainer (see below).

## AREE utility layer

Several lightweight Python steps (harmonization-shaping, manifest emission,
QC-metric summarization) run in public biocontainers images
(`quay.io/biocontainers/pandas:2.2.1` when they need pandas or numpy,
`quay.io/biocontainers/python:3.12.12` when they need only the standard
library) rather than a bespoke image, since no Dockerfile is built in this
MVP. These replaced `python:3.11-slim`, which has no pandas, numpy or `ps`. A production deployment should replace this with a pinned,
built-and-pushed `ghcr.io/<org>/aree-utils:<version>` image containing an
exact `requirements.txt` lock — tracked as future work, not implemented here.

## Apptainer / Singularity

Every `nextflow.config` in `workflows/*/` includes an `apptainer` profile that
reuses the same image references (Apptainer can pull Docker Hub / `quay.io`
images directly via the `docker://` URI scheme), for HPC environments where
Docker is unavailable. On Klone (UW Hyak), `-profile apptainer,klone` has been
exercised for the methylation workflow (`docs/running_on_klone.md`). The
RNA-seq runs committed from Klone so far used per-study software overrides
that predate these module images. Those overrides have since been removed
from `data/studies/*/run/klone.config` (each file notes what its runs used).

The RNA-seq module images then ran on Klone itself (2026-12-28, Slurm jobs
44886275 and 44889400): `-profile apptainer,klone` with no per-study
overrides, BARRETT2022's `heat_33c_vs_control` on six libraries (the first
500,000 read pairs of A1-A3 and C1-C3, streamed from ENA). All 24 tasks
completed in about 18 minutes each time, including the pull and conversion
of the 2.7 GB DESeq2 image. That is a test of the images, not a result.

The first of those runs found that the containers were not using only their
own packages. Klone bind-mounts `/mmfs1`, home directories included, into
every container, and Python inside the images imported
`~/.local/lib/python3.12/site-packages` ahead of the image's own: the
standardize step recorded pandas 2.3.1 from the home directory instead of
the image's 2.2.1, as had every RNA-seq manifest committed from Klone before
it. The klone profile already pointed `R_ENVIRON_USER`/`R_PROFILE_USER` at
`/dev/null`, which keeps R off `~/.Renviron` and a home `R_LIBS_USER`; it
now also sets `PYTHONNOUSERSITE=1`, and every workflow's `apptainer` profile
sets all three, for other hosts that mount home directories. The second run,
with that change, recorded the image's pandas 2.2.1, and its DESeq2 results
matched the first run's (log2 fold changes r = 0.999999; 336 of 337
padj < 0.05 genes shared; the small differences come from Salmon's
multithreaded quantification, which was redone).

Before that, the RNA-seq, proteomics and metabolomics module images were run
with `-profile apptainer` on a workstation (December 2026, Apptainer 1.6.1,
Nextflow 26.04.7, in an Ubuntu 24.04 arm64 VM running the amd64 images under
Rosetta emulation):

- metabolomics, raw mode on CI's targeted-panel fixture: all 9 steps;
  `check_metabolomics_raw_smoke.py` passes;
- proteomics, raw mode on CI's spectral-count fixture: all 8 steps;
  `check_proteomics_raw_smoke.py` passes;
- RNA-seq, a real raw run (FastQC, fastp, Salmon, viral quantification,
  DESeq2 with the 2.7 GB image, standardize, manifest, report: 32 tasks) on
  six simulated paired-end libraries (200 transcripts, about 25,000 pairs
  each, 20 genes given a ±1.9 log2 fold change; not in the repository).
  DESeq2 recovered them: mean log2 fold change 1.84 for the raised genes and
  −2.14 for the lowered ones, all 20 at padj < 0.05, with 1 of the 180
  unchanged genes also below 0.05.

One step needed a hand-pulled image on that arm64 host: `rocker/verse:4.5.2`
publishes no arm64 build, and Apptainer asks for the host's architecture, so
the report image was pulled first with
`apptainer pull --arch amd64 <cacheDir>/rocker-verse-4.5.2.img docker://rocker/verse:4.5.2`.
This does not arise on an x86_64 cluster such as Klone. The workstation run
did not use Slurm, Klone's Apptainer, or the per-study Klone configs.

## What is real vs. unverified here

- Real: `containers/chat/Dockerfile` is built and health-checked in CI and
  deployed to Cloud Run; the methylation workflow's Apptainer containers have
  been exercised on Klone; all process-level `container` directives are
  syntactically valid Nextflow.
- Verified under Docker (December 2026): the metabolomics workflow, end
  to end on CI's targeted-panel fixture; the proteomics workflow on the demo
  and CI's spectral-count fixture; the RNA-seq workflow on the demo, CI's raw
  fixtures (stub runs) and a real raw run on simulated reads.
- Verified under Apptainer on a workstation (December 2026): the same raw
  runs for metabolomics, proteomics and RNA-seq (see "Apptainer /
  Singularity").
- Not exercised: these RNA-seq, proteomics and metabolomics images under
  Apptainer on Klone. CI still runs those three workflows natively
  (`-profile local`), so it does not check the images.
