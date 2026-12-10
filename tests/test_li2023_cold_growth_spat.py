"""Curation tests for LI2023_COLD_GROWTH_SPAT.

Whole-body spat RNA-seq after 10 days at 15 C (slow growth) or 25 C (normal
growth), three libraries per temperature (Li et al. 2023, PRJNA951908).
The labels check out and the published DEG count is reproduced, but the
expressed-SNP check shows each temperature's libraries come from one pool:
effective n = 1 per temperature, so the study FAILED QC and nothing is
harmonized. These tests pin that decision and the evidence behind it.
"""
from __future__ import annotations

import csv
import json

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "LI2023_COLD_GROWTH_SPAT"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
GENO_DIR = STUDY_DIR / "genotype_check"
COMPARISON = "cold_15c_vs_25c_spat"


def _tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    return _tsv(STUDY_DIR / "samplesheet.tsv")


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_samplesheet_is_three_libraries_per_temperature(samplesheet):
    assert len(samplesheet) == 6
    for row in samplesheet:
        group = "NG" if row["sample_id"].startswith("C") else "SG"
        assert row["condition"] == group
    assert sorted(r["condition"] for r in samplesheet) == ["NG"] * 3 + ["SG"] * 3


def test_failed_qc_keeps_the_study_out_of_every_pool(study):
    assert study["qc_status"] == "failed"
    assert study["analysis_status"] == "in_progress"
    assert "low_replication" in study["quality_flags"]
    (comp,) = study["comparisons"]
    assert comp["comparison_id"] == COMPARISON
    assert not comp.get("meta_analysis_primary")
    assert comp["results_file"] is None


def test_labels_agree_with_the_paper():
    rows = _tsv(STUDY_DIR / "label_check.tsv")
    assert len(rows) == 4
    assert all(r["agrees"] == "True" for r in rows)
    (de,) = _tsv(STUDY_DIR / "de_share.tsv")
    assert abs(int(de["padj_lt_0_05_and_abs_lfc_gt_1"]) - 8627) < 1000


def test_slow_growth_group_is_under_the_dispersion_floor():
    rows = {r["condition"]: r for r in _tsv(STUDY_DIR / "replicate_dispersion_qc.tsv")}
    assert float(rows["SG"]["median_dispersion"]) < 0.005
    assert rows["SG"]["passes"] == "False"


def test_genotype_check_puts_each_temperature_on_one_pool():
    """Within a temperature, allele fractions differ about as little as two
    libraries of one RNA would; between temperatures, clearly more."""
    rows = _tsv(GENO_DIR / "pairwise_allele_fractions.tsv")
    assert len(rows) == 15
    within = [float(r["ratio_observed_to_same_RNA"]) for r in rows if r["same_arm"] == "True"]
    between = [float(r["ratio_observed_to_same_RNA"]) for r in rows if r["same_arm"] == "False"]
    assert len(within) == 6 and len(between) == 9
    assert max(within) < 1.4 < min(between)


def test_between_temperature_gap_is_not_allele_specific_expression():
    rows = [r for r in _tsv(GENO_DIR / "pairwise_allele_fractions_by_de.tsv")
            if r["stratum"] == "not_DE_padj_gt_0.5"]
    within = [float(r["ratio_observed_to_same_RNA"]) for r in rows if r["same_arm"] == "True"]
    between = [float(r["ratio_observed_to_same_RNA"]) for r in rows if r["same_arm"] == "False"]
    assert max(within) < min(between)


def test_run_is_archived_but_not_harmonized():
    manifest = STUDY_DIR / f"{STUDY_ID}_{COMPARISON}_workflow_manifest.json"
    assert json.loads(manifest.read_text())["comparison_id"] == COMPARISON
    assert (STUDY_DIR / f"{STUDY_ID}_{COMPARISON}_rnaseq_report.html").exists()
    assert not (STUDY_DIR / f"{STUDY_ID}_{COMPARISON}_dge_standardized.tsv").exists()


def test_fastq_manifest_covers_every_run_as_paired_end(samplesheet):
    manifest = _tsv(STUDY_DIR / "fastq_manifest.tsv")
    runs = {r["run_accession"] for r in samplesheet}
    assert {r["run_accession"] for r in manifest} == runs
    assert len(manifest) == 2 * len(runs)
    assert all(len(r["md5"]) == 32 for r in manifest)
