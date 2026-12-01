# Technical architecture

AREE is organized as five connected layers, following [design.md](design.md).
This page describes how they connect and which directories implement each
one.

```
Layer 1: Study Registry & Intake
        |  (registry/, src/intake)
        v
Layer 2: Standardized Reanalysis Workflows
        |  (workflows/, modules/, containers/)
        v
Layer 3: Cross-study Harmonization
        |  (src/harmonize)
        v
Layer 4: Meta-analysis & Prioritization
        |  (src/meta_analysis, src/prioritize)
        v
Layer 5: User-facing Outputs
           (app/, docs/, reports/)
           |
           |  read-only query layer (src/query) over reports/ or published Parquet
           +--> Explore page (docs/explore.qmd, in the browser)
           +--> MCP server (aree mcp, src/query/mcp_server.py)
           +--> Ask AREE chat service (aree chat-serve, src/chat) --> Anthropic API
```

## Layer 1: Study Registry and Dataset Intake

**Directories:** `registry/studies/` (one YAML per real study, plus
`_TEMPLATE.yaml` and `_batch_template.csv`), `registry/demo_studies/`
(simulated demo study YAMLs), `registry/controlled_vocabularies/` (species,
phenotype, stressor, assay-type, feature-type, tissue, life-stage,
mapping-confidence, and quality-flag ontologies), `registry/study_registry.csv`
and `registry/demo_study_registry.csv` (flat indexes of registered studies,
generated and not committed), `schemas/study.schema.json` (validation contract),
`src/intake/` (`schema_validate.py`, `registry.py`, `study_claims.py`,
`ena_samplesheet.py`, `fastq_mirror.py`, `fastq_stage.py`,
`reference_bundle.py`, `run_intake.py`, `supplementary_table.py`).

A study is registered by validating a YAML file against the JSON Schema and
controlled vocabularies (`aree validate-study`), then appending it to
`registry/study_registry.csv` (`aree register-study`, or `aree build-registry`
for all studies at once). The YAMLs are the source of truth; the CSV is a
gitignored index, so study branches developed in parallel never conflict on
it (see [parallel_study_runs.md](parallel_study_runs.md)). This layer records
facts about what was done — species, genome assembly, assay type, treatment
vs. control, sample sizes, data availability — never derived results. See
[adding_a_study.md](adding_a_study.md).

## Layer 2: Standardized Reanalysis Workflows {#layer-2-standardized-reanalysis}

**Directories:** `workflows/{rnaseq,methylation,proteomics,metabolomics}/`,
`modules/`, `containers/`, `config/`.

Nextflow workflows for raw-data reanalysis: FASTQ/read QC, alignment or
pseudoalignment, quantification or methylation calling, differential
analysis, and standardized result-table emission, per assay type. Every
workflow emits a machine-readable manifest (parameters, tool versions, input
checksums, QC metrics) alongside its result table. The RNA-seq raw path has
executed at full depth against real FASTQ, and all four processed-result
paths execute end to end. Current-version CI runs those processed paths and
structurally exercises the RNA-seq raw DAG with tiny fixtures and explicit
stubs. Real methylation and quantified-proteomics runs also exist; metabolomics
has fixture execution. Container profiles remain unverified; see
[roadmap.md](roadmap.md).

## Layer 3: Cross-study Harmonization

**Directories:** `src/harmonize/` (`core.py`, `identifiers.py`, `schema.py`,
`rnaseq.py`, `methylation.py`, `proteomics.py`, `metabolomics.py`),
`data/reference/crosswalk/` (real per-species crosswalks),
`data/reference/orthogroups/` (active OrthoFinder run), `data/mappings/`
(synthetic demo crosswalk, `ambiguous_symbol_map.yaml`, curated metabolite
maps), `schemas/evidence.schema.json`.

This is where assay-specific results (a DE table, a DMR table, a protein
abundance table, a metabolite feature table) are converted into the shared,
assay-agnostic evidence schema — one row per molecular feature per
comparison. `src/harmonize/identifiers.py` resolves feature identifiers
through the documented hierarchy (NCBI Gene ID > Ensembl > UniProt > locus ID
> gene symbol > orthogroup) and assigns a `mapping_confidence`. Output is
appended to `reports/evidence/evidence_table.tsv`, invoked via
`aree harmonize --study STUDY_ID [--input path/to/results.tsv]`. See
[identifier_mapping.md](identifier_mapping.md) and
[raw_vs_processed.md](raw_vs_processed.md).

## Layer 4: Meta-analysis and Candidate Prioritization

**Directories:** `src/meta_analysis/` (`pooling.py`, `effect_sizes.py`,
`orthogroups.py`, `run.py`), `src/prioritize/` (`scoring.py`, `rank.py`,
`cross_species.py`, `unpooled.py`), `src/reporting/` (`evidence_cards.py`,
`cross_species_cards.py`, `dashboard.py`, `manifest.py`, `species.py`,
`top_candidates.py`).

`aree meta-analyze` groups the evidence table by standardized feature,
phenotype, feature type, simulation origin, species taxid, and contrast type,
and pools effect sizes with a DerSimonian-Laird random-effects estimator
(`src/meta_analysis/pooling.py`), computed directly in Python rather than via an
R meta-analysis package (see [methods.md](methods.md)); `--level orthogroup`
pools species' gene-level estimates across species through orthogroups. Output
feeds `src/prioritize`, which computes a transparent, weighted candidate score
(`scoring.py`) and assigns one of four tiers (`high_priority_cross_study`,
`multi_omics_convergence`, `metabolite_linked_convergence`, `emerging`) using
hard gates that a score cannot override (`rank.py`). See
[interpreting_meta_analysis.md](interpreting_meta_analysis.md) and
[interpreting_candidate_scores.md](interpreting_candidate_scores.md).
`aree build-evidence-cards` (`src/reporting/evidence_cards.py`) ranks every
candidate into `reports/evidence_cards/candidates.tsv` and renders a markdown
evidence card for each candidate with a significant signal (pooled or
study-level BH-adjusted p ≤ 0.05 by default; `--all-cards` renders all), plus
an `index.json` of the cards written. Ranking and card rendering are a single
indexed pass over the evidence table, so a genome-wide pool of ~30,000
candidates ranks in seconds.

## Layer 5: User-facing Outputs

**Directories:** `app/` (Streamlit interface), `docs/` (this documentation
set, renderable as a Quarto site), `reports/` (generated evidence table,
meta-analysis tables, evidence cards — build artifacts, not source data).

The interface layer reads only already-generated files under `registry/` and
`reports/` (or their published copies) — it does not perform analysis itself.
`streamlit run app/main.py` launches the interactive filter/search layer; `quarto render docs/` builds
the static documentation/report site. Neither requires login or a hosted
deployment; both operate on the local filesystem. See
[installation.md](installation.md) for how to launch each.

### Query consumers of the evidence layer

**Directories:** `src/query/` (`__init__.py`, `site_export.py`,
`mcp_server.py`), `src/chat/`, `docs/explore.qmd`, `docs/ask.qmd`,
`docs/ask/`, `containers/chat/`.

Three consumers answer questions about the evidence without running the
pipeline. All three go through one read-only query layer (`src/query/`), so
they return the same numbers as each other and as the evidence cards. The
layer reads what Layers 3 and 4 have already written, either the TSVs under
`reports/` or the Parquet tables `aree export-site-data` publishes with the
site, and queries them with DuckDB. It never recomputes a meta-analysis or
writes anything. Every record keeps its provenance and its `simulated` flag,
and a missing pipeline output is reported as missing, not as "no evidence".

- **Explore page.** The published Parquet, queried in the visitor's browser
  with DuckDB-WASM. Static; no server.
- **MCP server.** `aree mcp` exposes nine read-only query tools to Claude or
  another MCP client, over stdio on the user's machine
  (`--transport streamable-http` serves HTTP, without authentication). Its server
  instructions carry the interpretation rules: cite `study_id`s, flag
  simulated and conflicting evidence, never call a candidate validated or
  causal. With `--data-dir` it answers from the published tables
  (`aree fetch-site-data`) instead of a local pipeline run. Optional `mcp`
  extra.
- **Ask AREE.** `aree chat-serve` is a FastAPI service in which Claude
  answers website questions by calling the same nine queries, restricted to
  real studies. The static Ask page streams answers from it. It is the only
  part of AREE that runs as a hosted service and the only one that calls an
  external API (Anthropic's). It holds the API key, so the site never does,
  and it enforces the cost and abuse limits. The container is rebuilt with the
  freshly published tables and redeployed to Cloud Run after each site build
  (`.github/workflows/chat-deploy.yml`). Optional `chat` extra.

None of these is a dependency of Layers 1–4, and nothing in them writes back
into the registry or the evidence. See [querying_aree.md](querying_aree.md)
and [ask_aree.md](ask_aree.md).

## Cross-cutting concerns

- **Provenance** (source accession, checksums, tool versions, workflow
  version, `date_generated`, `generated_by`) is threaded through every layer
  from intake to evidence card — see
  [governance_and_provenance.md](governance_and_provenance.md).
- **Controlled vocabularies** (`registry/controlled_vocabularies/`) are
  shared across Layer 1 (study registration) and Layer 3 (evidence records),
  so a phenotype or stressor term means the same thing at both stages.
- **`common`** (`src/common/`) centralizes shared paths (`REPO_ROOT`,
  `REGISTRY_DIR`, `EVIDENCE_TABLE_PATH`, etc.), YAML/JSON IO, checksum
  helpers, and controlled-vocabulary loaders used by every other package.

## Related documentation

- [design.md](design.md) — full data model and rationale behind this layering
- [roadmap.md](roadmap.md) — what is complete/runnable vs. scaffolded per layer
