"""Curation tests for CSIRO2021_POLYIC_POMS.

CSIRO poly(I:C) immune-priming RNA-seq of Magallana gigas spat before OsHV-1
exposure (PRJNA1329333, 16 pooled-spat libraries, public 2026-10-02). The study
is registered from deposited metadata and PARKED: no BioSample carries a
treatment attribute and no publication exists, so no library can be assigned to
an arm.

These tests pin the decisions that are easy to erode later:

* no arm assignment is inferred from the submitter's run-alias numbering, which
  falls in four suggestive blocks of four;
* the phenotype stays immune_responsiveness, not the disease_resistance the
  project title invites (the CALLA2026_OSHV lesson);
* unknown exposure parameters stay null;
* the study stays unanalysed and unharmonized while the design is unknown.
"""
from __future__ import annotations

import csv

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "CSIRO2021_POLYIC_POMS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID

# cg_NN (sample_alias) -> the submitter's own number in run_alias AB-cg-N.
# Four blocks of four, with gaps. Suggestive of four arms; not a label.
SUBMITTER_NUMBERS = {
    "cg_01": "1", "cg_02": "2", "cg_03": "3", "cg_04": "4",
    "cg_05": "9", "cg_06": "10", "cg_07": "11", "cg_08": "12",
    "cg_09": "25", "cg_10": "26", "cg_11": "27", "cg_12": "28",
    "cg_13": "33", "cg_14": "34", "cg_15": "35", "cg_16": "36",
}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def comparison(study):
    assert len(study["comparisons"]) == 1
    return study["comparisons"][0]


def test_registered_against_the_bioproject_and_not_simulated(study):
    assert study["accessions"]["bioproject"] == "PRJNA1329333"
    assert study["simulated"] is False
    assert study["species"] == "Magallana gigas"


def test_no_publication_is_claimed(study):
    """No paper exists for this deposit; a DOI must not appear without one."""
    assert study["accessions"]["doi"] is None
    assert "No associated publication" in study["citation"]


def test_study_stays_parked_while_the_design_is_unknown(study):
    assert study["qc_status"] == "not_started"
    assert study["analysis_status"] == "not_started"


def test_no_library_is_assigned_to_an_arm(comparison):
    """sample_size counts assigned samples. Sixteen libraries exist; none is
    assigned, and inventing an assignment is the failure this pins."""
    assert comparison["sample_size"] == 0
    assert comparison["biological_replicates"] == 0
    assert comparison["results_file"] is None


def test_samplesheet_holds_every_run_and_assigns_no_group(samplesheet):
    assert len(samplesheet) == 16
    aliases = {row["sample_alias"] for row in samplesheet}
    assert aliases == set(SUBMITTER_NUMBERS)

    # condition is the submitter's own number, so every library is its own
    # group. If a real design is ever joined in, this test should be replaced,
    # not deleted: it exists so no one quietly fills the column in by hand.
    for row in samplesheet:
        expected = SUBMITTER_NUMBERS[row["sample_alias"]]
        assert row["submitter_sample"] == expected
        assert row["condition"] == expected

    conditions = [row["condition"] for row in samplesheet]
    assert len(set(conditions)) == 16, "no two libraries may share a group"


def test_run_alias_blocks_are_not_treated_as_arms(samplesheet):
    """The numbering falls in four blocks of four. That is recorded, and it is
    not an arm assignment: no four libraries share a condition."""
    numbers = sorted(int(row["submitter_sample"]) for row in samplesheet)
    assert numbers == [1, 2, 3, 4, 9, 10, 11, 12, 25, 26, 27, 28, 33, 34, 35, 36]

    by_condition = {}
    for row in samplesheet:
        by_condition.setdefault(row["condition"], []).append(row)
    assert max(len(v) for v in by_condition.values()) == 1


def test_phenotype_is_not_upgraded_to_disease_resistance(comparison):
    """The BioProject is titled 'Enhancing resistance ...', but no survival or
    viral-load outcome is reported for these animals. See CALLA2026_OSHV."""
    assert comparison["phenotype"] == "immune_responsiveness"
    assert comparison["resilience_classification"] == "stress_response"
    assert comparison["phenotype_direction"] == "not_applicable"


def test_poly_ic_is_microbial_exposure_not_pathogen_challenge(comparison):
    """poly(I:C) is a viral mimic. The OsHV-1 transfer is common to both arms,
    so it is not the contrast's stressor."""
    assert comparison["stressor_standardized"] == "microbial_exposure"
    assert "poly(I:C)" in comparison["stressor_original"]
    assert "OsHV-1" in comparison["control_condition"]
    assert "OsHV-1" in comparison["treatment_condition"]


def test_unknown_exposure_parameters_stay_null(comparison):
    """Bath concentration, duration and timing are absent from the deposit."""
    assert comparison["exposure_intensity"] is None
    assert comparison["exposure_duration"] is None
    assert comparison["exposure_timing"] is None


def test_quality_flags_and_limitations_record_the_blockers(study):
    flags = set(study["quality_flags"])
    assert "ambiguous_phenotype_definition" in flags
    assert "raw_data_available" in flags

    # Not low_replication: nothing says replication is low here, and a
    # hand-written flag would survive the arms being assigned. While
    # biological_replicates is 0, compute_quality_flags derives it anyway.
    assert "low_replication" not in flags
    limitations = study["limitations"]
    assert "BLOCKING" in limitations
    assert "POOL" in limitations


def test_fastq_manifest_covers_both_mates_of_every_run(samplesheet):
    with open(STUDY_DIR / "fastq_manifest.tsv", encoding="utf-8") as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    assert len(manifest) == 32
    runs = {row["run_accession"] for row in samplesheet}
    assert {row["run_accession"] for row in manifest} == runs
    for row in manifest:
        assert row["md5"]
        assert int(row["bytes"]) > 0
