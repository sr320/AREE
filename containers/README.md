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
| DESeq2 differential expression | `bioconductor/bioconductor_docker:RELEASE_3_18` |
| Standardize / manifest / viral summary (Python) | `python:3.11-slim` |
| Report render (Quarto) | `ghcr.io/quarto-dev/quarto:1.5.57` |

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

| Step | Image (illustrative tag) |
|---|---|
| Table harmonization / normalization (Python) | `python:3.11-slim` (AREE utility layer, see below) |
| Differential abundance (limma, R/Bioconductor) | `bioconductor/bioconductor_docker:RELEASE_3_18` |
| Report render (Quarto) | `ghcr.io/quarto-dev/quarto:1.5.57` |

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
2026; it has not yet run under Apptainer.

## AREE utility layer

Several lightweight Python steps (harmonization-shaping, manifest emission,
QC-metric summarization) are declared against a plain `python:3.11-slim` base
plus `pandas`/`pyyaml` rather than a bespoke image, since no Dockerfile is
built in this MVP. A production deployment should replace this with a pinned,
built-and-pushed `ghcr.io/<org>/aree-utils:<version>` image containing an
exact `requirements.txt` lock — tracked as future work, not implemented here.

## Apptainer / Singularity

Every `nextflow.config` in `workflows/*/` includes an `apptainer` profile that
reuses the same image references (Apptainer can pull Docker Hub / `quay.io`
images directly via the `docker://` URI scheme), for HPC environments where
Docker is unavailable. On Klone (UW Hyak), `-profile apptainer,klone` has been
exercised for the methylation workflow (`docs/running_on_klone.md`); the
metabolomics images have run under Docker only, and the RNA-seq and proteomics
module images remain unverified.

## What is real vs. unverified here

- Real: `containers/chat/Dockerfile` is built and health-checked in CI and
  deployed to Cloud Run; the methylation workflow's Apptainer containers have
  been exercised on Klone; all process-level `container` directives are
  syntactically valid Nextflow.
- Verified under Docker only: the metabolomics workflow, end to end on CI's
  targeted-panel fixture (December 2026).
- Unverified: the RNA-seq and proteomics module images (several still name
  `python:3.11-slim`, `bioconductor_docker:RELEASE_3_18` and the quarto image,
  which lack pandas, `ps`, needed R packages or R; real RNA-seq runs override
  them per study). CI runs all three workflows natively (`-profile local`).
