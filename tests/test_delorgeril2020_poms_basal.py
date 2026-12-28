"""Curation tests for DELORGERIL2020_POMS_BASAL.

Basal (unexposed) transcriptomes of three POMS-resistant and three
POMS-susceptible C. gigas families, de Lorgeril et al. 2020 BMC Genomics 21:63
(doi:10.1186/s12864-020-6471-x), one arm of the 597-run BioProject PRJNA423079.

These tests pin the decisions that are easy to erode later:

* the arms hold the right families on the right side, and the resistant arm is
  the treatment arm (phenotype_direction increase);
* the contrast is fitted on families (3 units vs 3), not on the 36 libraries,
  so biological_replicates stays 3 and the config keeps --replicate_unit family;
* the study claims only the 36 "-C-T0" RNA-seq libraries of the BioProject, and
  the metatranscriptomic libraries of another arm can never enter a contrast
  because `assay` is part of the condition;
* the contrast stays a baseline_phenotype_difference with no applied stressor,
  and its limitations keep saying that family differences are confounded with
  broodstock origin.
"""
from __future__ import annotations

import csv

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "DELORGERIL2020_POMS_BASAL"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = STUDIES_DIR.parent.parent / "config" / f"{STUDY_ID}.config"

SUSCEPTIBLE = ("11", "14", "15")
RESISTANT = ("21", "23", "48")


@pytest.fixture(scope="module")
def study() -> dict:
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def comparison(study: dict) -> dict:
    assert len(study["comparisons"]) == 1
    return study["comparisons"][0]


@pytest.fixture(scope="module")
def sheet() -> list[dict]:
    with (STUDY_DIR / "samplesheet.tsv").open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.fixture(scope="module")
def basal(sheet: list[dict]) -> list[dict]:
    return [r for r in sheet if r["unexposed"] == "-C" and r["assay"] == "RNAseq"]


def test_basal_arm_is_six_families_two_cohorts_three_pools(basal: list[dict]) -> None:
    assert len(basal) == 36
    assert sorted({r["family"] for r in basal}, key=int) == sorted(
        SUSCEPTIBLE + RESISTANT, key=int
    )
    for family in SUSCEPTIBLE + RESISTANT:
        for cohort in ("A", "M"):
            rows = [r for r in basal if r["family"] == family and r["cohort"] == cohort]
            assert len(rows) == 3, (family, cohort)
    # Every basal library is at T0 and unexposed.
    assert {r["timepoint"] for r in basal} == {"0"}


def test_basal_libraries_match_the_publication_platform(basal: list[dict]) -> None:
    """The arm was identified by platform and depth; keep that check alive."""
    assert {r["instrument_model"] for r in basal} == {"NextSeq 550"}
    assert {r["library_layout"] for r in basal} == {"SINGLE"}
    depths = [int(r["read_count"]) for r in basal]
    assert min(depths) >= 30_000_000 and max(depths) <= 40_000_000


def test_cohorts_are_distinguished_by_age(basal: list[dict]) -> None:
    """A = Atlantic (5 months), M = Mediterranean (7 months) rests on this."""
    assert {r["age"] for r in basal if r["cohort"] == "A"} == {"5 months"}
    assert {r["age"] for r in basal if r["cohort"] == "M"} == {"7 months"}


def test_arms_put_each_family_on_the_right_side(comparison: dict) -> None:
    control = comparison["control_condition"]
    treatment = comparison["treatment_condition"]
    for family in SUSCEPTIBLE:
        assert f"S_F{family}" in control
        assert f"S_F{family}" not in treatment
    for family in RESISTANT:
        assert f"R_F{family}" in treatment
        assert f"R_F{family}" not in control
    # The resistant families are the treatment arm, so the phenotype rises.
    assert comparison["phenotype"] == "disease_resistance"
    assert comparison["phenotype_direction"] == "increase"


def test_config_arms_agree_with_the_registration() -> None:
    text = CONFIG_PATH.read_text()
    control = next(line for line in text.splitlines() if line.strip().startswith("control_level"))
    treatment = next(line for line in text.splitlines() if line.strip().startswith("treatment_level"))
    for family in SUSCEPTIBLE:
        for cohort in ("A", "M"):
            assert f"{cohort}F{family}_C_T0_RNAseq" in control
            assert f"{cohort}F{family}_C_T0_RNAseq" not in treatment
    for family in RESISTANT:
        for cohort in ("A", "M"):
            assert f"{cohort}F{family}_C_T0_RNAseq" in treatment
            assert f"{cohort}F{family}_C_T0_RNAseq" not in control


def test_contrast_is_fitted_on_families_not_libraries(comparison: dict) -> None:
    assert comparison["sample_size"] == 36
    # Three independent units per arm, not 18 libraries.
    assert comparison["biological_replicates"] == 3
    assert "--replicate_unit family" in comparison["control_condition"]
    assert "--replicate_unit family" in comparison["treatment_condition"]
    assert "replicate_unit  = 'family'" in CONFIG_PATH.read_text()


def test_assay_is_part_of_the_condition(sheet: list[dict]) -> None:
    """Metatranscriptomic libraries share group labels with another arm."""
    meta = [r for r in sheet if r["assay"] == "Metatranscripto"]
    assert meta, "the BioProject's metatranscriptomic arm should be in the sheet"
    assert all(r["condition"].endswith("_Metatranscripto") for r in meta)
    assert all(r["condition"].endswith("_RNAseq")
               for r in sheet if r["assay"] == "RNAseq")
    text = CONFIG_PATH.read_text()
    assert "_Metatranscripto" not in text.split("control_level")[1]


def test_study_claims_only_its_own_arm(study: dict, sheet: list[dict]) -> None:
    """The sheet covers the whole BioProject; the study does not."""
    assert len(sheet) == 282
    assert "36 basal libraries" in study["accessions"]["sra"]
    # fetch-fastq would stage the whole project, so the header must warn.
    header = STUDY_PATH.read_text().split("study_id:")[0]
    assert "fetch-fastq" in header


def test_no_applied_stressor_and_null_exposure(comparison: dict) -> None:
    assert comparison["contrast_type"] == "baseline_phenotype_difference"
    assert comparison["stressor_standardized"] == "no_applied_stressor"
    assert comparison["exposure_intensity"] is None
    assert comparison["exposure_duration"] is None
    assert comparison["exposure_timing"] is None
    assert comparison["resilience_classification"] == "resilience"


def test_phenotype_is_measured_and_its_unit_recorded(study: dict, comparison: dict) -> None:
    assert comparison["phenotype_unit"] == "percent_mortality_in_four_infection_trials"
    # The mortality table is transcribed in the file so the claim is checkable.
    text = STUDY_PATH.read_text()
    assert "Table 1" in text
    assert "90-100%" in text or "90-100 %" in text


def test_limitations_keep_the_confounds_visible(study: dict) -> None:
    limitations = study["limitations"]
    for phrase in ("broodstock origin", "pool of 10", "never challenged"):
        assert phrase in limitations
    assert "family_level_replication" in study["quality_flags"]
    # Three units per arm is not low replication by AREE's rule.
    assert "low_replication" not in study["quality_flags"]


def test_study_is_not_yet_analysed(study: dict) -> None:
    assert study["analysis_status"] == "not_started"
    assert study["qc_status"] == "not_started"
    assert study["comparisons"][0]["results_file"] is None
    assert study["analysis_mode"] == "raw_reanalysis"
