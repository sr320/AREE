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
simulated four-fold changes. It has not yet run under Apptainer with these
images.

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
spectral-count raw fixture (`check_proteomics_raw_smoke.py` passes). It has
not yet run under Apptainer.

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
RNA-seq, proteomics and metabolomics module images have run under Docker only;
the RNA-seq runs committed from Klone so far used per-study software
overrides that predate these module images. Those overrides have since been
removed from `data/studies/*/run/klone.config` (each file notes what its runs
used), so the next Klone RNA-seq run will be the first to use these images
under Apptainer.

## What is real vs. unverified here

- Real: `containers/chat/Dockerfile` is built and health-checked in CI and
  deployed to Cloud Run; the methylation workflow's Apptainer containers have
  been exercised on Klone; all process-level `container` directives are
  syntactically valid Nextflow.
- Verified under Docker only (December 2026): the metabolomics workflow, end
  to end on CI's targeted-panel fixture; the proteomics workflow on the demo
  and CI's spectral-count fixture; the RNA-seq workflow on the demo, CI's raw
  fixtures (stub runs) and a real raw run on simulated reads.
- Not exercised: these images under Apptainer for RNA-seq, proteomics and
  metabolomics. CI still runs those three workflows natively
  (`-profile local`), so it does not check the images.
