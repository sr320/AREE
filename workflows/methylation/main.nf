#!/usr/bin/env nextflow
/*
 * AREE methylation / WGBS / EM-seq workflow
 *
 * STATUS: processed_results_harmonization executes end to end against the
 * bundled demo and is covered by current-version CI. The raw Bismark/methylKit
 * path and all declared containers remain unexecuted; see README.md.
 *
 * Branches on params.mode:
 *   - raw_reanalysis:
 *       FASTQC -> TRIM_GALORE -> BISMARK_GENOME_PREPARATION + BISMARK_ALIGN
 *       -> BISMARK_DEDUPLICATE -> BISMARK_METHYLATION_EXTRACTOR
 *       (or, with align_chunk_pairs: COUNT_READ_PAIRS -> TRIM_ALIGN_CHUNK
 *       -> MERGE_DEDUP_CHUNKS -> BISMARK_METHYLATION_EXTRACTOR)
 *       -> COVERAGE_FILTER -> DMR_METHYLKIT -> ANNOTATE_REGIONS
 *       -> STANDARDIZE_OUTPUT -> EMIT_MANIFEST -> RENDER_REPORT
 *   - processed_results_harmonization:
 *       STANDARDIZE_OUTPUT (validate/reshape processed_results TSV)
 *       -> EMIT_MANIFEST (with raw-QC-not-verified warning)
 *       -> RENDER_REPORT
 */

nextflow.enable.dsl = 2

include { FASTQC }                          from '../../modules/methylation/fastqc.nf'
include { TRIM_GALORE }                     from '../../modules/methylation/trim_galore.nf'
include { BISMARK_GENOME_PREPARATION }      from '../../modules/methylation/bismark_align.nf'
include { BISMARK_ALIGN }                   from '../../modules/methylation/bismark_align.nf'
include { BISMARK_DEDUPLICATE }             from '../../modules/methylation/bismark_align.nf'
include { COUNT_READ_PAIRS }                from '../../modules/methylation/bismark_chunked.nf'
include { TRIM_ALIGN_CHUNK }                from '../../modules/methylation/bismark_chunked.nf'
include { MERGE_DEDUP_CHUNKS }              from '../../modules/methylation/bismark_chunked.nf'
include { BISMARK_METHYLATION_EXTRACTOR }   from '../../modules/methylation/bismark_methylation_extractor.nf'
include { COVERAGE_FILTER }                 from '../../modules/methylation/coverage_filter.nf'
include { DMR_METHYLKIT }                   from '../../modules/methylation/dmr_methylkit.nf'
include { DMR_POOLED_TILES }                from '../../modules/methylation/dmr_pooled_tiles.nf'
include { ANNOTATE_REGIONS }                from '../../modules/methylation/annotate_regions.nf'
include { STANDARDIZE_OUTPUT }              from '../../modules/methylation/standardize_output.nf'
include { EMIT_MANIFEST }                   from '../../modules/methylation/emit_manifest.nf'
include { RENDER_REPORT }                   from '../../modules/methylation/render_report.nf'

def paramsAsJson() {
    // Explicit, auditable parameter dump for the manifest -- not "defaults",
    // per docs/design.md Sec. 4 provenance model.
    def dump = [
        mode                 : params.mode,
        study_id             : params.methylation?.study_id,
        comparison_id        : params.methylation?.comparison_id,
        min_coverage         : params.methylation?.min_coverage,
        qvalue_cutoff        : params.methylation?.qvalue_cutoff,
        meth_diff_cutoff     : params.methylation?.meth_diff_cutoff,
        dmr_mode             : params.methylation?.dmr_mode,
        tile_size            : params.methylation?.tile_size,
        tile_step            : params.methylation?.tile_step,
        dmr_engine           : params.methylation?.dmr_engine ?: 'methylkit',
        dmr_features         : params.methylation?.dmr_features ?: 'tiles',
        unit_min_coverage    : params.methylation?.unit_min_coverage,
        tile_min_cpgs        : params.methylation?.tile_min_cpgs,
        replicate_unit       : params.methylation?.replicate_unit ?: null,
        block_by             : params.methylation?.block_by ?: null,
        design_sheet         : params.methylation?.design_sheet ?: null,
        trim_galore_args     : params.methylation?.trim_galore_args ?: '',
        bismark_align_args   : params.methylation?.bismark_align_args ?: '',
        align_chunk_pairs    : params.methylation?.align_chunk_pairs ?: null,
        extractor_args       : params.methylation?.extractor_args ?: '',
        promoter_upstream_bp : params.methylation?.promoter_upstream_bp,
        genome_assembly      : params.genome_assembly,
    ]
    return groovy.json.JsonOutput.toJson(dump)
}

workflow {

    def study_id      = params.methylation.study_id
    def comparison_id = params.methylation.comparison_id
    def run_start_iso = workflow.start.toString()
    def report_template = file("${projectDir}/assets/report_template.qmd")
    def collect_versions_py = file("${projectDir}/../../modules/shared/collect_versions.py", checkIfExists: true)

    if (params.mode == 'raw_reanalysis') {

        // ---- Raw-data reanalysis branch ------------------------------------
        // Expects paired-end FASTQ, a genome FASTA, and a GTF annotation.
        reads_ch = Channel
            .fromFilePairs(params.reads, checkIfExists: true)

        genome_fasta_ch = Channel.fromPath(params.genome_fasta, checkIfExists: true)
        annotation_gtf_ch = Channel.fromPath(params.annotation_gtf, checkIfExists: true)

        FASTQC(reads_ch)

        BISMARK_GENOME_PREPARATION(genome_fasta_ch)

        // align_chunk_pairs > 0: each library is trimmed, aligned and
        // deduplicated as chunks of that many read pairs, with every
        // read-sized intermediate on node-local scratch (modules/methylation/
        // bismark_chunked.nf). Unset or 0: TRIM_GALORE -> BISMARK_ALIGN ->
        // BISMARK_DEDUPLICATE, one task per library.
        def chunk_pairs = (params.methylation.align_chunk_pairs ?: 0) as long
        def align_versions_ch
        if (chunk_pairs > 0) {
            COUNT_READ_PAIRS(reads_ch)
            chunk_reads_ch = COUNT_READ_PAIRS.out.counted.flatMap { sample_id, reads, n_text ->
                def n = n_text.trim() as long
                if (n < 1) error "no read pairs counted for ${sample_id}"
                def n_chunks = ((n + chunk_pairs - 1) / chunk_pairs) as int
                def key = groupKey(sample_id, n_chunks)
                (0..<n_chunks).collect { i ->
                    def first = i * chunk_pairs + 1
                    def last  = Math.min((i + 1) * chunk_pairs, n)
                    tuple(key, String.format('chunk%04d', i + 1), first, last, reads)
                }
            }
            TRIM_ALIGN_CHUNK(chunk_reads_ch, BISMARK_GENOME_PREPARATION.out.genome_dir.first())
            MERGE_DEDUP_CHUNKS(
                TRIM_ALIGN_CHUNK.out.chunk_bam
                    .groupTuple()
                    .map { key, chunk_ids, bams, reports, trim_reports ->
                        tuple(key.toString(), chunk_ids, bams, reports, trim_reports.flatten())
                    }
            )
            dedup_bam_ch = MERGE_DEDUP_CHUNKS.out.dedup_bam
            align_versions_ch = TRIM_ALIGN_CHUNK.out.versions
                .mix(MERGE_DEDUP_CHUNKS.out.versions)
        } else {
            TRIM_GALORE(reads_ch)
            BISMARK_ALIGN(
                TRIM_GALORE.out.trimmed_reads,
                BISMARK_GENOME_PREPARATION.out.genome_dir.first()
            )
            BISMARK_DEDUPLICATE(BISMARK_ALIGN.out.bam)
            dedup_bam_ch = BISMARK_DEDUPLICATE.out.dedup_bam
            align_versions_ch = TRIM_GALORE.out.versions
                .mix(BISMARK_ALIGN.out.versions)
                .mix(BISMARK_DEDUPLICATE.out.versions)
        }

        extracted_ch = BISMARK_METHYLATION_EXTRACTOR(
            dedup_bam_ch,
            BISMARK_GENOME_PREPARATION.out.genome_dir.first()
        )

        filtered_ch = COVERAGE_FILTER(
            extracted_ch.cx_report,
            params.methylation.min_coverage
        )

        // Collect all per-sample filtered CX reports into ordered lists so
        // DMR_METHYLKIT can build methylKit's sample.id/treatment vectors.
        // sample_sheet maps sample_id -> treatment (0=control, 1=treatment),
        // supplied via params.methylation.sample_sheet (a simple CSV:
        // sample_id,treatment).
        sample_sheet_ch = Channel
            .fromPath(params.methylation.sample_sheet, checkIfExists: true)
            .splitCsv(header: true)
            .map { row -> tuple(row.sample_id, row.treatment as Integer) }

        dmr_inputs_ch = filtered_ch.filtered_report
            .join(sample_sheet_ch)
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { rows ->
                def sample_ids = rows.collect { it[0] }
                def cx_reports = rows.collect { it[1] }
                def treatments = rows.collect { it[2] }
                tuple(sample_ids, cx_reports, treatments)
            }

        dmr_ch = dmr_inputs_ch.map { sample_ids, cx_reports, treatments ->
            tuple(study_id, comparison_id, cx_reports, sample_ids, treatments)
        }

        // Family-level (or other unit-level) replication: the design sheet
        // maps each library to its unit. Without replicate_unit the step is
        // unchanged and fits libraries as independent.
        def replicate_unit = params.methylation.replicate_unit ?: ''
        if (replicate_unit && !params.methylation.design_sheet) {
            error "methylation.replicate_unit '${replicate_unit}' needs methylation.design_sheet naming a TSV with that column"
        }
        // Matched sets (limma only): block_by names a design-sheet column, e.g.
        // the population contributing one animal to each arm, or the animal
        // sampled before and after; the test is then ~ block + treatment.
        def block_by = params.methylation.block_by ?: ''
        if (block_by && !params.methylation.design_sheet) {
            error "methylation.block_by '${block_by}' needs methylation.design_sheet naming a TSV with that column"
        }
        if (block_by && (params.methylation.dmr_engine ?: 'methylkit') != 'limma') {
            error "methylation.block_by is supported only with methylation.dmr_engine = 'limma'"
        }
        design_sheet_ch = (replicate_unit || block_by)
            ? Channel.fromPath(params.methylation.design_sheet, checkIfExists: true).first()
            : Channel.value(file("${projectDir}/assets/NO_DESIGN_SHEET"))

        def dmr_engine = params.methylation.dmr_engine ?: 'methylkit'
        if (!(dmr_engine in ['methylkit', 'limma', 'dss'])) {
            error "methylation.dmr_engine must be 'methylkit', 'limma' or 'dss', got '${dmr_engine}'"
        }
        dmr_result_ch = dmr_engine in ['limma', 'dss']
          ? DMR_POOLED_TILES(
            dmr_ch.map { it[0] },
            dmr_ch.map { it[1] },
            dmr_ch.map { it[2] },
            dmr_ch.map { it[3] },
            dmr_ch.map { it[4] },
            params.methylation.unit_min_coverage,
            params.methylation.qvalue_cutoff,
            params.methylation.meth_diff_cutoff,
            params.methylation.tile_size,
            params.methylation.tile_min_cpgs,
            replicate_unit,
            block_by,
            design_sheet_ch,
            dmr_engine,
            params.methylation.dmr_features ?: 'tiles',
            annotation_gtf_ch,
            params.methylation.promoter_upstream_bp
          )
          : DMR_METHYLKIT(
            dmr_ch.map { it[0] },
            dmr_ch.map { it[1] },
            dmr_ch.map { it[2] },
            dmr_ch.map { it[3] },
            dmr_ch.map { it[4] },
            params.methylation.min_coverage,
            params.methylation.qvalue_cutoff,
            params.methylation.meth_diff_cutoff,
            params.methylation.dmr_mode,
            params.methylation.tile_size,
            params.methylation.tile_step,
            replicate_unit,
            design_sheet_ch
        )

        annotated_ch = ANNOTATE_REGIONS(
            study_id,
            comparison_id,
            dmr_result_ch.dmr_table,
            annotation_gtf_ch,
            params.methylation.promoter_upstream_bp
        )

        standardized_ch = STANDARDIZE_OUTPUT(
            study_id,
            comparison_id,
            annotated_ch.annotated_table,
            params.mode
        )

        qc_files_ch = dmr_result_ch.qc_metrics
            .concat(annotated_ch.qc_metrics)
            .concat(standardized_ch.qc_metrics)
            .collect()

        warnings_ch = Channel.value([])

        // Each process's versions.yml, merged by EMIT_MANIFEST into the
        // manifest's software_versions. A process added to this DAG must add
        // its .out.versions here too (tests/test_workflow_versions.py checks).
        versions_ch = FASTQC.out.versions
            .mix(BISMARK_GENOME_PREPARATION.out.versions)
            .mix(align_versions_ch)
            .mix(BISMARK_METHYLATION_EXTRACTOR.out.versions)
            .mix(COVERAGE_FILTER.out.versions)
            // Only the DMR process that ran has outputs; the ternary reads that one.
            .mix(dmr_engine in ['limma', 'dss'] ? DMR_POOLED_TILES.out.versions : DMR_METHYLKIT.out.versions)
            .mix(ANNOTATE_REGIONS.out.versions)
            .mix(STANDARDIZE_OUTPUT.out.versions)
            .collect()

        manifest_ch = EMIT_MANIFEST(
            study_id,
            comparison_id,
            params.mode,
            standardized_ch.standardized_table,
            qc_files_ch,
            paramsAsJson(),
            warnings_ch,
            workflow.manifest.version ?: '0.1.0-scaffold',
            run_start_iso,
            versions_ch,
            collect_versions_py
        )

        RENDER_REPORT(
            study_id,
            comparison_id,
            standardized_ch.standardized_table,
            manifest_ch.manifest,
            report_template,
            params.mode
        )

    } else if (params.mode == 'processed_results_harmonization') {

        // ---- Processed-results harmonization branch ------------------------
        // Expects a single DMR-shaped TSV; raw QC/coverage are not
        // independently verifiable in this mode (flagged explicitly below).
        processed_ch = Channel.fromPath(params.methylation.processed_results, checkIfExists: true)

        standardized_ch = STANDARDIZE_OUTPUT(
            study_id,
            comparison_id,
            processed_ch,
            params.mode
        )

        qc_files_ch = standardized_ch.qc_metrics.collect()

        warnings_ch = Channel.value([
            'raw_data_not_available: this study was processed in ' +
            'processed_results_harmonization mode; read QC, alignment, ' +
            'coverage, and DML/DMR-calling steps were performed by the ' +
            'original study authors and were not re-run or independently ' +
            'verified by AREE.'
        ])

        versions_ch = STANDARDIZE_OUTPUT.out.versions.collect()

        manifest_ch = EMIT_MANIFEST(
            study_id,
            comparison_id,
            params.mode,
            standardized_ch.standardized_table,
            qc_files_ch,
            paramsAsJson(),
            warnings_ch,
            workflow.manifest.version ?: '0.1.0-scaffold',
            run_start_iso,
            versions_ch,
            collect_versions_py
        )

        RENDER_REPORT(
            study_id,
            comparison_id,
            standardized_ch.standardized_table,
            manifest_ch.manifest,
            report_template,
            params.mode
        )

    } else {
        error "Unknown params.mode '${params.mode}': expected 'raw_reanalysis' or 'processed_results_harmonization'"
    }

    // Neither `params` nor `workflow` resolves inside a closure nested in the
    // workflow body, so snapshot both into locals the handler can capture.
    def _params = params
    def _wf = workflow
    // Moved inside the entry workflow: strict DSL2 (Nextflow 25.10+) rejects
    // `workflow.onComplete` as a script-level statement.
    workflow.onComplete {
        log.info """
        AREE methylation workflow (${_params.mode}) finished.
        Study:      ${_params.methylation?.study_id}
        Comparison: ${_params.methylation?.comparison_id}
        Output dir: ${_params.outdir}/methylation
        Success:    ${_wf.success}
        NOTE: this is a scaffold workflow; see workflows/methylation/README.md
        for what has and has not actually been executed/verified.
        """
    }
}
