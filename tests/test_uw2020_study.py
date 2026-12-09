"""Curation tests for UW2020_OA_PLOIDY_WGBS.

WGBS of adult ctenidia from diploid and triploid Pacific oysters held at water
pH 8.2 or 7.7, six oysters per ploidy x pH cell (BioProject PRJNA682817,
unpublished). These tests pin the deposited design and the curation decisions
that are easy to erode later: one oyster per library, only the two
within-ploidy pH contrasts, both exposure_only, the diploid one primary, the
non-directional alignment setting, and the archived reanalysis (a null in both
comparisons, with the alignment-level QC not archived).
"""
from __future__ import annotations

import csv
import gzip
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "UW2020_OA_PLOIDY_WGBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID

# comparison_id -> (reference level, treatment level, primary, methylKit sheet,
#                   units, gene units, intergenic tiles, CpGs in all units)
EXPECTED = {
    "diploid_ph7_7_vs_ph8_2": (
        "2N_HI", "2N_LOW", True, "methylkit_samplesheet.csv",
        25647, 17249, 8398, 997124),
    "triploid_ph7_7_vs_ph8_2": (
        "3N_HI", "3N_LOW", False, "methylkit_samplesheet_triploid_ph7_7_vs_ph8_2.csv",
        27111, 18139, 8972, 1117455),
}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_four_cells_of_six_oysters(samplesheet):
    assert len(samplesheet) == 24
    cells = Counter(r["condition"] for r in samplesheet)
    assert cells == Counter({f"{p}_{ph}": 6 for p in ("2N", "3N") for ph in ("HI", "LOW")})
    # One oyster (BioSample) per library.
    assert len({r["sample_accession"] for r in samplesheet}) == 24
    assert len({r["run_accession"] for r in samplesheet}) == 24
    for r in samplesheet:
        assert r["sample_alias"] == f"{r['ploidy']}_{r['ph']}_{r['replicate']}"
        assert r["condition"] == f"{r['ploidy']}_{r['ph']}"
        assert r["tissue"] == "ctenidia"
        assert r["library_layout"] == "PAIRED"


@pytest.mark.parametrize("cid", sorted(EXPECTED))
def test_methylkit_sheets_code_low_ph_as_treatment(samplesheet, cid):
    reference, treatment, _primary, sheet, *_ = EXPECTED[cid]
    with open(STUDY_DIR / sheet) as fh:
        coded = {r["sample_id"]: r["treatment"] for r in csv.DictReader(fh)}
    expected = {r["run_accession"]: "1" if r["condition"] == treatment else "0"
                for r in samplesheet if r["condition"] in (reference, treatment)}
    assert coded == expected
    assert Counter(coded.values()) == Counter({"0": 6, "1": 6})


def test_run_script_lists_both_comparisons_with_their_sheets():
    with open(STUDY_DIR / "run" / "comparisons.tsv") as fh:
        rows = {r["comparison_id"]: r["sample_sheet"] for r in csv.DictReader(fh, delimiter="\t")}
    assert rows == {cid: f"data/studies/{STUDY_ID}/{v[3]}" for cid, v in EXPECTED.items()}


def test_comparisons_are_within_ploidy_exposure_only(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    # Ploidy contrasts are deliberately not registered.
    assert set(comps) == set(EXPECTED)
    for cid, (reference, treatment, primary, *_rest) in EXPECTED.items():
        c = comps[cid]
        assert bool(c.get("meta_analysis_primary")) is primary, cid
        assert c["tissue"] == "gill" and c["life_stage"] == "adult"
        assert c["stressor_standardized"] == "ocean_acidification"
        assert c["contrast_type"] == "exposure_response"
        # No phenotype was measured: exposure only, no direction.
        assert c["resilience_classification"] == "exposure_only"
        assert c["phenotype_direction"] == "not_applicable"
        assert c["exposure_duration"] is None
        assert c["sample_size"] == 12 and c["biological_replicates"] == 6
        assert reference in c["control_condition"] and "pH 8.2" in c["control_condition"]
        assert treatment in c["treatment_condition"] and "pH 7.7" in c["treatment_condition"]
        assert c["results_file"] == (
            f"data/studies/{STUDY_ID}/{STUDY_ID}_{cid}_dmr_standardized.tsv.gz")


def test_reanalysis_harmonized_with_warnings(study):
    assert study["analysis_mode"] == "raw_reanalysis"
    assert study["analysis_status"] == "harmonized"
    # Warnings: alignment-level QC of the full run was not archived, and the
    # triploid comparison's direction skew is unexplained.
    assert study["qc_status"] == "passed_with_warnings"
    notes = study["provenance"]["curation_notes"]
    assert "qc_status is passed_with_warnings" in notes
    assert "were not archived" in notes and "direction skew" in notes
    # Unpublished, tank layout unknown: the caution flag stays.
    assert study["accessions"]["doi"] is None
    assert "tank_level_replication" in study["quality_flags"]
    # n = 6 per arm is not low_replication (n < 3 per group).
    assert "low_replication" not in study["quality_flags"]
    # The null is recorded as a limit on what was tested, not as no effect.
    assert "does not show that pH has no effect" in study["limitations"]


def test_config_reproduces_the_run_settings():
    config = (REPO_ROOT / "config" / f"{STUDY_ID}.config").read_text()
    params = config.split("params {", 1)[1].split("process {", 1)[0]
    assert "bismark_align_args = '--non_directional --score_min L,0,-0.6'" in params
    assert "extractor_args = '--ignore_3prime 1 --ignore_3prime_r2 1'" in params
    assert "dmr_engine        = 'limma'" in params
    assert "dmr_features      = 'genes'" in params
    # One oyster per library, no pairing: no replicate unit, no blocking.
    assert "replicate_unit" not in params
    assert "block_by" not in params
    # The Klone overlay changes only paths, chunking and resources.
    klone = (STUDY_DIR / "run" / "klone.config").read_text()
    for key in ("bismark_align_args", "extractor_args", "dmr_engine", "min_coverage", "block_by"):
        assert f"{key} " not in klone and f"{key}=" not in klone, key


@pytest.mark.parametrize("cid", sorted(EXPECTED))
def test_archived_results_are_limma_nulls(study, cid):
    *_design, n_units, n_genes, n_tiles, n_cpgs = EXPECTED[cid]
    comp = next(c for c in study["comparisons"] if c["comparison_id"] == cid)
    with gzip.open(REPO_ROOT / comp["results_file"], "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == n_units
    genes = [r for r in rows if r["region_id"].startswith("GENE_")]
    tiles = [r for r in rows if r["region_id"].startswith("TILE_")]
    assert len(genes) == n_genes and len({r["gene_id"] for r in genes}) == n_genes
    assert len(tiles) == n_tiles and len(genes) + len(tiles) == n_units
    assert {r["annotation_context"] for r in genes} == {"gene_body"}
    assert {r["annotation_context"] for r in tiles} == {"intergenic"}
    assert all(r["gene_id"] in ("", "NA") for r in tiles)
    assert {r["analysis_method"] for r in rows} == {"limma_pooled_genes"}
    # Poolable: every unit has a standard error and an unadjusted p-value.
    assert all(r["se_meth_diff_percent"] not in ("", "NA") for r in rows)
    assert all(r["pvalue"] not in ("", "NA") for r in rows)
    # A null: nothing at q < 0.05, and the count of small p-values is within
    # 15% of the 1% expected under the null.
    assert min(float(r["qvalue"]) for r in rows) > 0.05
    n_small_p = sum(float(r["pvalue"]) < 0.01 for r in rows)
    assert 0.85 * 0.01 * n_units < n_small_p < 1.15 * 0.01 * n_units

    with open(STUDY_DIR / f"{STUDY_ID}_{cid}_dmr_qc.tsv") as fh:
        qc = next(csv.DictReader(fh, delimiter="\t"))
    assert qc["n_samples"] == "12" and qc["n_replicate_units"] == "12"
    assert qc["n_candidate_regions"] == str(n_units)
    assert qc["n_significant_regions"] == "0"
    assert qc["engine"] == "limma" and qc["dmr_mode"] == "genes"
    assert qc["replicate_unit"] == "NA" and qc["block_by"] == "NA"
    assert qc["min_coverage"] == "10" and qc["tile_min_cpgs"] == "10"
    assert qc["qvalue_cutoff"] == "0.05" and qc["meth_diff_cutoff"] == "10"
    assert qc["destranded"] == "TRUE"
    assert qc["n_cpgs_all_units"] == str(n_cpgs)

    with open(STUDY_DIR / f"{STUDY_ID}_{cid}_standardize_qc.tsv") as fh:
        sqc = next(csv.DictReader(fh, delimiter="\t"))
    assert sqc["source_mode"] == "raw_reanalysis"
    assert sqc["n_input_rows"] == sqc["n_output_rows"] == str(n_units)
    assert sqc["n_dropped_missing_coordinates"] == "0"
    assert sqc["n_intergenic_regions_kept"] == str(n_tiles)

    with open(STUDY_DIR / f"{STUDY_ID}_{cid}_annotation_qc.tsv") as fh:
        contexts = {r["annotation_context"]: int(r["n_regions"])
                    for r in csv.DictReader(fh, delimiter="\t")}
    assert contexts["gene_body"] == n_genes and contexts["intergenic"] == n_tiles

    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").read_text())
    assert manifest["warnings"] == []
    assert manifest["comparison_id"] == manifest["parameters"]["comparison_id"] == cid
    assert manifest["mode"] == "raw_reanalysis"
    params = manifest["parameters"]
    assert params["bismark_align_args"] == "--non_directional --score_min L,0,-0.6"
    assert params["extractor_args"] == "--ignore_3prime 1 --ignore_3prime_r2 1"
    assert params["dmr_engine"] == "limma" and params["dmr_features"] == "genes"
    assert params["block_by"] is None and params["replicate_unit"] is None
    assert params["genome_assembly"] == "GCF_963853765.1"
    assert manifest["qc_metrics"]["n_standardized_regions"] == n_units
    # The warning behind qc_status: alignment-level coverage was not recorded.
    assert manifest["qc_metrics"]["mean_coverage"] is None
    assert manifest["qc_metrics"]["pct_regions_passing_coverage_filter"] is None


@pytest.mark.parametrize("cid", sorted(EXPECTED))
def test_run_trace_covers_the_comparisons_twelve_libraries(samplesheet, cid):
    reference, treatment, *_ = EXPECTED[cid]
    runs = {r["run_accession"] for r in samplesheet if r["condition"] in (reference, treatment)}
    with open(STUDY_DIR / "run" / "pipeline_info" / cid / "execution_trace.txt") as fh:
        tasks = list(csv.DictReader(fh, delimiter="\t"))
    assert {t["status"] for t in tasks} <= {"COMPLETED", "CACHED"}
    extracted = {t["name"].split("(")[1].rstrip(")") for t in tasks
                 if t["name"].startswith("BISMARK_METHYLATION_EXTRACTOR")}
    assert extracted == runs


def test_fastq_manifest_covers_every_run_paired_with_md5s(samplesheet):
    with open(STUDY_DIR / "fastq_manifest.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    per_run = Counter(r["run_accession"] for r in rows)
    assert set(per_run) == {r["run_accession"] for r in samplesheet}
    assert set(per_run.values()) == {2}
    assert all(len(r["md5"]) == 32 and int(r["bytes"]) > 0 for r in rows)
