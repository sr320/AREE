"""Curation tests for VENKATARAMAN2022_OA_GONAD_WGBS.

WGBS of adult Pacific oyster gonad after seven weeks at pH 7.31 vs 7.82,
4 v 4 oysters, from FFPE histology blocks. The BioSamples carry no treatment,
so the design is joined from the Roberts lab's own analysis files. These
tests pin that join (libraries zr3616_1-4 = low pH), the exposure_only
classification, the non-directional library settings, and the null result
recorded for the harmonized comparison.
"""
from __future__ import annotations

import csv
import gzip

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "VENKATARAMAN2022_OA_GONAD_WGBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"

# Library zr3616_N is BioSample isolate 'oyster N'; 1-4 low pH, 5-8 ambient.
EXPECTED_ARMS = {
    "SRR18052418": ("zr3616_8", "ambient"),
    "SRR18052419": ("zr3616_7", "ambient"),
    "SRR18052420": ("zr3616_6", "ambient"),
    "SRR18052421": ("zr3616_5", "ambient"),
    "SRR18052422": ("zr3616_4", "low"),
    "SRR18052423": ("zr3616_3", "low"),
    "SRR18052424": ("zr3616_2", "low"),
    "SRR18052425": ("zr3616_1", "low"),
}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def comparison(study):
    (comp,) = study["comparisons"]
    return comp


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_samplesheet_arms_follow_the_lab_treatment_vector(samplesheet):
    got = {r["run_accession"]: (r["library"], r["ph_treatment"]) for r in samplesheet}
    assert got == EXPECTED_ARMS


def test_methylkit_sheet_codes_low_ph_as_treatment(samplesheet):
    arm = {r["run_accession"]: r["ph_treatment"] for r in samplesheet}
    with open(STUDY_DIR / "methylkit_samplesheet.csv") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 8
    for r in rows:
        assert arm[r["sample_id"]] == ("low" if r["treatment"] == "1" else "ambient")


def test_exposure_only_with_no_phenotype_direction(comparison):
    assert comparison["stressor_standardized"] == "ocean_acidification"
    assert comparison["resilience_classification"] == "exposure_only"
    assert comparison["contrast_type"] == "exposure_response"
    assert comparison["phenotype_direction"] == "not_applicable"
    assert comparison["biological_replicates"] == 4


def test_non_directional_settings_from_the_subset_check():
    cfg = CONFIG_PATH.read_text()
    assert "--non_directional" in cfg
    assert "--clip_R1 10 --clip_R2 10" in cfg
    assert "--ignore_r2 1" in cfg


def test_run_and_harmonized(study, comparison):
    assert study["analysis_mode"] == "raw_reanalysis"
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"
    assert (REPO_ROOT / comparison["results_file"]).exists()
    cid = comparison["comparison_id"]
    assert (STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").exists()


def test_null_result_is_recorded(study, comparison):
    """No unit reaches q < 0.05; the curation notes say so."""
    with gzip.open(REPO_ROOT / comparison["results_file"], "rt") as fh:
        q = [float(r["qvalue"]) for r in csv.DictReader(fh, delimiter="\t")]
    assert len(q) == 65713
    assert min(q) > 0.05
    assert "exposure_only null" in study["provenance"]["curation_notes"]


def test_library_qc_covers_every_run(samplesheet):
    with open(STUDY_DIR / "library_qc.tsv") as fh:
        qc = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["run_accession"] for r in qc} == set(EXPECTED_ARMS)
    for r in qc:
        assert 55 < float(r["unique_mapping_pct"]) < 65
        assert float(r["chh_methylation_pct"]) < 1.0


def test_fastq_manifest_covers_every_run_as_paired_end():
    with open(STUDY_DIR / "fastq_manifest.tsv") as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["run_accession"] for r in manifest} == set(EXPECTED_ARMS)
    assert len(manifest) == 16
    assert all(len(r["md5"]) == 32 for r in manifest)
