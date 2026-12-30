"""Curation tests for FALLET2022_MICROBIAL_PRIMING_WGBS.

WGBS of day-120 Pacific oyster juveniles (pools) whose larvae were reared in
seawater carrying donor-oyster microbiota or in UV-treated seawater, two
families, 6 v 6 pools. The design comes from the BioSample attributes. These
tests pin the 12-library block (EMP_F1_H0), the arm and family of each run,
the microbial_exposure / exposure_response classification, the directional
library settings, the family block, and the null result recorded for the
harmonized comparison.
"""
from __future__ import annotations

import csv
import gzip

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "FALLET2022_MICROBIAL_PRIMING_WGBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"

# run -> (isolation_source, isolate), from the BioSamples (library *_EMP_F1_H0_*).
EXPECTED_ARMS = {
    "SRR11244946": ("Exposed", "Family_32"),
    "SRR11244947": ("Exposed", "Family_32"),
    "SRR11244949": ("Exposed", "Family_32"),
    "SRR11244950": ("UV", "Family_32"),
    "SRR11244951": ("UV", "Family_32"),
    "SRR11244952": ("UV", "Family_32"),
    "SRR11244953": ("Exposed", "Family_11"),
    "SRR11244954": ("Exposed", "Family_11"),
    "SRR11244955": ("Exposed", "Family_11"),
    "SRR11244956": ("UV", "Family_11"),
    "SRR11244957": ("UV", "Family_11"),
    "SRR11244958": ("UV", "Family_11"),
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


def test_library_names_agree_with_biosample_attributes(samplesheet):
    """Arm (NSI = Exposed, C = UV) and family in every WGBS library name match the attributes."""
    assert len(samplesheet) == 47
    for r in samplesheet:
        name = r["sample_alias"].replace("-", "_")  # the F2 aliases use hyphens
        assert name.startswith("F11_" if r["isolate"] == "Family_11" else "F32_")
        assert ("_NSI_" in name) == (r["condition"] == "Exposed")
        assert ("_C_" in name) == (r["condition"] == "UV")


def test_reanalyzed_block_is_the_day_120_f1_libraries(samplesheet):
    block = {
        r["run_accession"]: (r["condition"], r["isolate"])
        for r in samplesheet
        if "_EMP_F1_H0_" in r["sample_alias"]
    }
    assert block == EXPECTED_ARMS


def test_methylkit_sheet_codes_exposed_as_treatment():
    with open(STUDY_DIR / "methylkit_samplesheet.csv") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 12
    for r in rows:
        arm, _ = EXPECTED_ARMS[r["sample_id"]]
        assert r["treatment"] == ("1" if arm == "Exposed" else "0")


def test_microbial_exposure_with_survival_phenotype(comparison):
    assert comparison["stressor_standardized"] == "microbial_exposure"
    assert comparison["phenotype"] == "disease_resistance"
    assert comparison["phenotype_direction"] == "increase"
    assert comparison["resilience_classification"] == "resilience"
    assert comparison["contrast_type"] == "exposure_response"
    assert comparison["biological_replicates"] == 6


def test_directional_settings_and_family_block():
    cfg = CONFIG_PATH.read_text()
    assert "--non_directional" not in cfg
    assert "--ignore 2 --ignore_r2 3 --ignore_3prime_r2 1" in cfg
    assert "block_by = 'isolate'" in cfg


def test_run_and_harmonized(study, comparison):
    assert study["analysis_mode"] == "raw_reanalysis"
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed"
    assert (REPO_ROOT / comparison["results_file"]).exists()
    cid = comparison["comparison_id"]
    assert (STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").exists()


def test_null_result_is_recorded(study, comparison):
    """No unit reaches q < 0.05; the curation notes say so."""
    with gzip.open(REPO_ROOT / comparison["results_file"], "rt") as fh:
        q = [float(r["qvalue"]) for r in csv.DictReader(fh, delimiter="\t")]
    assert len(q) == 120842
    assert min(q) > 0.05
    assert "exposure_response null" in study["provenance"]["curation_notes"]


def test_library_qc_covers_every_run():
    with open(STUDY_DIR / "library_qc.tsv") as fh:
        qc = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["run_accession"]: (r["condition"], r["family"]) for r in qc} == EXPECTED_ARMS
    for r in qc:
        assert 50 < float(r["unique_mapping_pct"]) < 65
        assert float(r["chh_methylation_pct"]) <= 1.0


def test_fastq_manifest_covers_every_wgbs_run_as_paired_end(samplesheet):
    with open(STUDY_DIR / "fastq_manifest.tsv") as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}
    assert len(manifest) == 94
    assert all(len(r["md5"]) == 32 for r in manifest)
