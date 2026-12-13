# AREE — Aquaculture Resilience Evidence Engine

AREE is an open, reproducible research resource that converts fragmented public
omics datasets into **harmonized, comparable resilience-biomarker evidence** for
Pacific oyster (*Crassostrea gigas*), and is deliberately extensible to other
shellfish and aquaculture organisms.

It operationalizes Objective 1 of the AREE proposal:

> *Develop standardized open-access, user-friendly, reproducible bioinformatics
> pipelines for resilience biomarker discovery through systematic reanalysis,
> data integration, and meta-analysis.*

AREE is **an evidence engine, not a claims engine.** It identifies associations
and evidence convergence across studies and molecular layers — never confirmed
mechanistic causation — and it never presents a statistically significant hit
in a single study as a validated biomarker.

> **Every demo dataset is clearly labeled SIMULATED and is kept separate from
> real evidence.** The simulated studies live in `registry/demo_studies/`, apart
> from the real public studies in `registry/studies/`. They are pipeline
> fixtures: they exercise the methylation, proteomics, metabolomics,
> processed-only, imperfect-mapping and conflicting-direction paths that real
> data does not reach yet, and they let the pipeline run on a clean machine.
> They are not findings, so the study registry, `aree top-candidates`, the
> dashboard and the Streamlit app leave them out unless you pass
> `--include-simulated` (or tick the app's sidebar toggle). Only harmonized
> real-study outputs may be interpreted as real evidence (see
> [docs/adding_a_study.md](docs/adding_a_study.md)). Retire a demo study once a
> real study exercises the same path.

**Progress and findings dashboard:** <https://sr320.github.io/AREE/>
— what has been registered, harmonized, pooled, and ranked so far, regenerated
from the pipeline's own outputs on every push to `main`
([how it is built](#progress-dashboard)).

## The five layers

1. **Study registry & intake** (`registry/`, `src/intake/`) — machine-readable
   dataset registration with controlled vocabularies for phenotypes and
   stressors, plus schema validation.
2. **Standardized reanalysis workflows** (`workflows/`, `modules/`) — Nextflow
   DSL2 scaffolds for RNA-seq, methylation, proteomics, and metabolomics, in
   raw-reanalysis or processed-results modes.
3. **Cross-study harmonization** (`src/harmonize/`) — a shared, assay-agnostic
   evidence schema plus identifier mapping with explicit confidence levels.
4. **Meta-analysis & candidate prioritization** (`src/meta_analysis/`,
   `src/prioritize/`) — random-effects pooling, heterogeneity statistics, and a
   transparent (non-black-box) candidate score with hard tier gates.
5. **User-facing outputs** (`app/`, `docs/`, `src/reporting/`) — a Streamlit
   interface, a Quarto documentation site, and per-candidate evidence cards.

## Installation

Requires Python ≥ 3.9.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev,app]"

# Add `intake` if you will convert published .xls/.xlsx supplementary tables:
#   pip install -e ".[dev,app,intake]"
```

See [docs/installation.md](docs/installation.md) for details.

## Quick start (runs entirely on bundled demo data)

```bash
# 1. Validate a study registration file
aree validate-study registry/demo_studies/GIGAS_HEAT01.yaml

# 2. Register every demo study (every study with simulated: true; six oyster, one mussel)
for sid in $(aree study-ids --simulated); do aree register-study "registry/demo_studies/$sid.yaml"; done
aree list-studies --include-simulated

# 3. Harmonize each study into the shared evidence table
for sid in $(aree study-ids --simulated); do
  aree harmonize --study "$sid"
done

# (or harmonize a single processed results table)
aree harmonize --study GIGAS_SAL04 \
  --input data/demo/proteomics/GIGAS_SAL04_low_salinity_vs_control_protein_abundance_demo.tsv

# 4. Run a meta-analysis
aree meta-analyze --phenotype thermal_tolerance --feature-type gene
aree meta-analyze --feature-type gene

# 5. Generate biomarker evidence cards, then summarize the top candidates per phenotype
aree build-evidence-cards --phenotype thermal_tolerance
aree top-candidates --n 10 --include-simulated

# 6. Build the docs site (with the progress dashboard) / launch the interface
aree build-dashboard --include-simulated
quarto render docs
streamlit run app/main.py
```

Or run the whole demo in one step:

```bash
make demo
```

## Repository structure

```
AREE/
├── README.md, LICENSE, CITATION.cff, CONTRIBUTING.md, CODE_OF_CONDUCT.md
├── pyproject.toml, Makefile
├── docs/                      # Quarto site + narrative + how-to documentation
├── schemas/                   # JSON Schema: study, evidence, and metabolite-link provenance
├── registry/
│   ├── studies/               # real per-study YAML registrations (+ templates)
│   ├── demo_studies/          # SIMULATED demo study YAMLs (pipeline fixtures)
│   ├── controlled_vocabularies/  # species, phenotype, stressor, tissue, life-stage, etc.
│   ├── study_registry.csv     # real-study index, generated by `aree build-registry` (not committed)
│   └── demo_study_registry.csv  # demo-study index, generated alongside it (not committed)
├── workflows/                 # Nextflow DSL2 workflows (rnaseq/methylation/proteomics/metabolomics)
├── modules/                   # reusable Nextflow process modules per assay (+ shared version helper)
├── containers/                # workflow container strategy + Ask AREE chat Dockerfile
├── config/                    # shared Nextflow config (base, demo), autopilot/data_host YAML, per-study configs
├── data/
│   ├── demo/                  # SIMULATED demo result tables per assay
│   ├── studies/               # real-study sample sheets, FASTQ manifests, intake configs, standardized results
│   ├── reference/             # genome/annotation metadata
│   │   ├── crosswalk/         # REAL per-species identifier crosswalks + provenance sidecars
│   │   └── orthogroups/       # OrthoFinder cross-species orthogroup runs + active.yaml
│   └── mappings/              # SYNTHETIC demo crosswalk, ambiguous-symbol map, curated metabolite maps
├── scripts/                   # QC, pre-screen, harmonization, eval, Klone/Raven helper scripts
├── src/
│   ├── common/                # shared paths, IO, vocabulary loaders
│   ├── intake/                # schema validation, registry, ENA/FASTQ/reference/supplementary intake
│   ├── harmonize/             # per-assay harmonizers -> shared evidence schema
│   ├── meta_analysis/         # random-effects pooling (gene + orthogroup) + heterogeneity
│   ├── prioritize/            # transparent scoring, tier gating, cross-species + unpooled ranking
│   ├── reporting/             # evidence cards, cross-species cards, dashboard, manifests
│   ├── mappings/              # real crosswalks (NCBI/UniProt + GFF), orthogroups, KEGG metabolite links
│   ├── query/                 # read-only DuckDB query layer, Parquet site export, MCP server
│   ├── chat/                  # Ask AREE FastAPI chat service
│   ├── autopilot/             # Klone Slurm/Nextflow run monitor and resume helper
│   ├── validation/            # reusable validation + study-PR scope checks
│   └── aree/                  # the `aree` CLI
├── app/                       # Streamlit interface
├── reports/                   # generated outputs (gitignored)
├── tests/                     # pytest suite
└── .github/workflows/         # CI, GitHub Pages deploy, Ask AREE deploy, autopilot heartbeat
```

## Command reference

| Command | Purpose |
|---|---|
| `aree validate-study <file>` | Validate a study YAML against schema + controlled vocabularies |
| `aree register-study <file> [--update]` | Add (or update) a study in the registry |
| `aree fetch-samplesheet --bioproject <acc> --study <id> [--library-strategy RNA-Seq] [--design-table <tsv> --design-join <attr>]` | Build a sample sheet + checksummed FASTQ manifest from a BioProject's deposited metadata; warns and shows per-strategy group sizes when a project mixes RNA-seq with, e.g., 16S amplicon runs; `--design-table` joins groups from an authors' table when the BioSamples do not carry them |
| `aree mirror-fastq [--plan] [--study <id>] [--max-gb <G>]` | Prefetch the FASTQ of studies still to be analysed to the lab data host (gannet), verified against NCBI's and ENA's checksums and read counts; rerun nightly from raven until complete ([docs/fastq_mirror.md](docs/fastq_mirror.md)) |
| `aree fetch-fastq --study <id> [--dry-run] [--source auto\|mirror\|ena]` | Stage a study's FASTQ into `data/raw/<id>/`, from the gannet mirror where it has a file and ENA otherwise; resumes, MD5-verifies every file, and records what was checked in `fastq_staged.tsv` |
| `aree intake-supplementary <config> [--check]` | Convert a published supplementary table into AREE result files; `--check` verifies committed files still reproduce |
| `aree list-studies [--include-simulated]` | List registered real studies (and, with the flag, the demo studies) and their pipeline status |
| `aree study-ids [--simulated \| --real]` | Print registered study_ids, one per line, read from `registry/studies/` and `registry/demo_studies/`; the demo list the Makefile and CI use |
| `aree build-registry [--strict]` | Rebuild the (uncommitted) `registry/study_registry.csv` index from every study YAML |
| `aree start-study --accession <acc> --study-id <id>` | Claim a study for this machine: branch `study/<acc>/<id>` in its own worktree, stub YAML + config, draft PR |
| `aree check-study-scope --branch <b>` | Fail if a study branch changes files its study does not own (run by CI) |
| `aree harmonize --study <id> [--input <file>]` | Harmonize a study (or one processed table) into the evidence table |
| `aree meta-analyze [--phenotype <p>] [--feature-type <t>] [--level gene\|orthogroup] [--include-multi-copy]` | Random-effects meta-analysis over the evidence table, with BH-adjusted p-values per phenotype / feature-type family; `--level orthogroup` pools species' gene-level estimates across species through single-copy orthogroups |
| `aree build-cross-species-cards [--phenotype <p>] [--feature-type <t>] [--max-adjusted-p <q>] [--all-cards] [--include-multi-copy]` | Tier orthogroup-level (cross-species) results into `reports/evidence_cards/cross_species/candidates.tsv` and write a card per significant row showing every species side by side |
| `aree build-evidence-cards [--phenotype <p>] [--feature-type <t>] [--max-adjusted-p <q>] [--all-cards]` | Rank every candidate into `reports/evidence_cards/candidates.tsv` and write an evidence card for each one with a BH-adjusted p ≤ `q` (default 0.05, pooled or in any contributing study) |
| `aree top-candidates [--n <N>] [--candidates <path>] [--out <path>] [--include-simulated]` | Regroup an existing `candidates.tsv` by phenotype and write the top `N` (default 10) per phenotype, ranked by tier then score, to `reports/top_candidates_summary.md`. Simulated demo candidates are left out unless `--include-simulated` |
| `aree build-crosswalk --taxid <n> [--slug <s>]` | Build a real identifier crosswalk from NCBI Gene + UniProtKB for a registered species |
| `aree build-crosswalk --taxid <n> --slug <s> --from-gff <gff3> --proteins <faa> --uniprot-fasta <fa.gz> --uniprot-release <r>` | Build a crosswalk for a genome with no NCBI Gene records from the authors' annotation and a recorded DIAMOND search (WP7) |
| `aree build-metabolite-links [--offline]` | Build the real *C. gigas* metabolite → enzyme / transporter gene link table from the KEGG REST API and BRITE ko02000 (curated compounds only; output is git-ignored, not redistributed). See [docs/metabolite_gene_links.md](docs/metabolite_gene_links.md) |
| `aree fetch-reference --assembly <acc> [--genome] [--proteins] [--plan] [--check]` | Fetch, verify and record a RefSeq reference bundle (transcriptome, GTF, tx2gene, optional genome, optional one-protein-per-gene proteome) |
| `aree build-orthogroups --orthofinder <path> [--threads N] [--activate]` | Infer orthogroups across every species with a crosswalk (OrthoFinder on RefSeq proteomes); writes `data/reference/orthogroups/<run_id>/` |
| `aree build-dashboard [--out <path>] [--include-simulated]` | Summarize registry, pipeline, and findings state into `docs/dashboard/data.json` (plus the top candidates' evidence cards) for the Quarto dashboard page. Simulated demo studies are left out unless `--include-simulated` |
| `aree export-site-data [--out <dir>] [--include-simulated]` | Export evidence, candidates and studies as Parquet (`docs/explore/data/`) for the site's in-browser [Explore page](https://sr320.github.io/AREE/explore.html); simulated demo data left out unless `--include-simulated`; needs the `site` extra |
| `aree fetch-site-data [--dest <dir>] [--url <url>]` | Download the published Explore-page tables and evidence cards (default `docs/explore/data/`), so `aree mcp --data-dir` can answer without running the pipeline |
| `aree chat-serve [--host <h>] [--port <p>] [--data-dir <dir>]` | Run the Ask AREE chat service locally: Claude answers plain-language questions by calling the read-only query tools, with rate and spend limits; needs the `chat` extra and an Anthropic API key. See [docs/ask_aree.md](docs/ask_aree.md) |
| `aree mcp [--transport stdio\|streamable-http] [--data-dir <dir>]` | Serve studies, evidence, candidates and evidence cards to MCP clients such as Claude, as read-only tools, from `reports/` or from published tables (`--data-dir`); needs the `mcp` extra (Python ≥ 3.10). See [docs/querying_aree.md](docs/querying_aree.md) |
| `aree autopilot <tick\|status\|track\|launch\|pause\|unpause\|untrack\|check-heartbeat>` | Monitor and (in `mode: resume`) resume Klone Slurm/Nextflow study runs and report status to GitHub. See [docs/running_on_klone.md](docs/running_on_klone.md#autopilot) |

## Working with real data

The quick start above runs on **simulated** studies and a **synthetic** crosswalk.
Real public studies live under `registry/studies/` (44 registered across oysters,
clams, and mussels, with 28 harmonized as of 2026-11-28 — see the live
[dashboard](https://sr320.github.io/AREE/) for current counts). The first real
registered study — `HESSER2024_VCOR`, curated from the open-access supplementary
tables of [Hesser et al. 2024](https://doi.org/10.3389/fimmu.2024.1380089)
(Vibrio coralliilyticus challenge of *C. gigas* larvae) — remains the shipped
processed-results intake example verified by CI. Harmonizing it uses the real
oyster crosswalk committed under `data/reference/crosswalk/`, which the study's
genome assembly selects automatically (see
[docs/identifier_mapping.md](docs/identifier_mapping.md)):

```bash
aree harmonize --study HESSER2024_VCOR
```

The result tables it harmonizes are themselves derived from the published
supplementary spreadsheet by a committed, re-runnable intake config — no manual
copy-paste step sits between the publication and the evidence:

```bash
aree intake-supplementary data/studies/HESSER2024_VCOR/intake.yaml --check
```

`--check` regenerates the tables into a temporary directory and compares
checksums against both the committed files and the committed provenance, so a
hand-edited result table or a swapped source artifact fails loudly. CI runs this
on every push. Drop `--check` to actually rewrite the files.

87.2% of its published identifiers resolve (274 `exact`, 32 `inferred` via NCBI's
retired-GeneID remapping); every unresolved identifier is a gene NCBI discontinued
without a replacement. Read
[docs/first_real_study.md](docs/first_real_study.md) before curating your own — it
records what broke the first time real data hit the pipeline.

Real and simulated evidence are kept strictly apart: `simulated` is a column in the
evidence schema and part of the meta-analysis grouping key, and each study selects
its crosswalk from its own `simulated` flag, so a real study will refuse to run
against the demo crosswalk.

Rebuild it only when the NCBI annotation changes (streams ~230 MB, 15-20 min):

```bash
aree build-crosswalk
```

The demo and real crosswalks are deliberately never merged — the demo's LOC
numbers collide with real NCBI GeneIDs that denote different genes. See
[docs/identifier_mapping.md](docs/identifier_mapping.md) for the coverage
figures and their consequences, in particular that UniProt links only 8.4% of
*M. gigas* genes, so proteomics evidence carries a much higher `unresolved`
rate than transcriptomics evidence. Identifiers retired by NCBI re-annotation
(9,057 of them) resolve to their current replacement as `inferred`; the 13,601
discontinued with no replacement stay `unresolved` by design.

## Documentation

Start with [docs/about.qmd](docs/about.qmd) or render the site with
`quarto render docs`. Key pages:

- [Why this resource matters](docs/why_it_matters.md)
- [Design document](docs/design.md) · [Technical architecture](docs/architecture.md)
- [Adding a study](docs/adding_a_study.md) · [Running studies on several machines](docs/parallel_study_runs.md) ·
  [Identifier mapping](docs/identifier_mapping.md)
- [Interpreting meta-analysis](docs/interpreting_meta_analysis.md) ·
  [Interpreting candidate scores](docs/interpreting_candidate_scores.md)
- [Governance & provenance](docs/governance_and_provenance.md) · [Roadmap](docs/roadmap.md)

## Progress dashboard

The site's home page, <https://sr320.github.io/AREE/>, is a one-screen
dashboard of where the effort stands: how many real studies, comparisons,
evidence records, and high-priority candidates exist, what the pooled evidence
currently says and what it does not, the top-ranked candidates with links to
their evidence cards, and the status of each real study. Simulated demo
evidence is excluded from its numbers.

Nothing on the page is typed in. `.github/workflows/pages.yml` registers every
real study, harmonizes each against its species' crosswalk, pools and ranks,
then runs `aree build-dashboard`, which writes `docs/dashboard/data.json` from those
outputs, and `quarto render docs` renders `docs/index.qmd` from it. To build
the same page locally:

```bash
make real-pool   # every committed result of every real study that passed QC, against each species' crosswalk
aree meta-analyze --feature-type gene
aree build-evidence-cards
aree build-cross-species-cards --feature-type gene
aree top-candidates
make dashboard   # aree build-dashboard + aree export-site-data + quarto render docs
```

The site is served from `docs/_site/`. For the first deployment, set the
repository's Pages source to **GitHub Actions** (Settings → Pages), or run:

```bash
gh api -X POST repos/sr320/AREE/pages -f build_type=workflow
```

## Querying the evidence

Three ways to ask questions of AREE's evidence without writing pipeline code
(details in [docs/querying_aree.md](docs/querying_aree.md) and
[docs/ask_aree.md](docs/ask_aree.md)):

- **Explore page** (<https://sr320.github.io/AREE/explore.html>): gene lookup with
  an effect plot, candidate and evidence filters, studies, and a SQL console,
  running in DuckDB-WASM in the browser against Parquet exports. No server, no login.
- **Ask AREE** (<https://sr320.github.io/AREE/ask.html>): plain-language Q&A on
  the website backed by the same read-only query layer (`aree chat-serve`).
- **MCP server** (`aree mcp`): connect Claude Desktop, Claude Code or another MCP
  client and ask in plain language ("which genes are significant for thermal
  tolerance in more than one real study, and do any conflict in direction?"). Answers
  come from read-only tools over the pipeline outputs or the published tables, with
  study and evidence ids cited.

```bash
pip install -e ".[site,mcp]"
aree export-site-data && quarto render docs   # Explore page, locally
claude mcp add aree -- aree mcp               # MCP server, in Claude Code

# Or, without running the pipeline: the published tables
aree fetch-site-data
claude mcp add aree -- aree mcp --data-dir "$PWD/docs/explore/data"
```

## Implementation status

This is a functioning MVP. See [docs/roadmap.md](docs/roadmap.md) for a candid
breakdown of what is **complete and runnable** (schemas, registry, harmonization
for all four assay types, meta-analysis, prioritization, evidence cards, CLI,
Streamlit app, Quarto docs, tests, CI) versus **scaffolded but not yet
production-ready** (container verification and some assay-specific raw paths).
Real RNA-seq, methylation and quantified-proteomics results have been harmonized
across Pacific oyster, eastern oyster, Manila clam, hard clam, and Mediterranean
mussel, with orthogroup mapping and cross-species analysis implemented. See the
generated [dashboard](https://sr320.github.io/AREE/) for current coverage and
[implementation status](docs/implementation_status.md) for the remaining
limitations.

## License

MIT — see [LICENSE](LICENSE).

## Citation

See [CITATION.cff](CITATION.cff).
