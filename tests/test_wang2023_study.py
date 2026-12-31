"""Curation tests for WANG2023_INTERTIDAL_TRANSGEN_WGBS.

WGBS of adult gill from wild intertidal and wild subtidal Laoting oysters (F0)
and from F1 and F2 of the intertidal F0 bred in a subtidal area, each with and
without a laboratory heat shock; 8 groups x 3 libraries, all under one
BioSample, so the design comes from the run library_name. These tests pin the
group of every run, the five prespecified comparisons and their sample sheets,
the stress_response / exposure_only classification, the directional library
and M-bias settings, and the null results recorded for every comparison.
"""
from __future__ import annotations

import csv
import gzip
import re

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "WANG2023_INTERTIDAL_TRANSGEN_WGBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"

# comparison -> (control group, treatment group), groups as <gen>_<habitat>_<C|H>.
EXPECTED_COMPARISONS = {
    "heat_vs_control_f0_subtidal": ("F0_Sub_C", "F0_Sub_H"),
    "heat_vs_control_f0_intertidal": ("F0_In_C", "F0_In_H"),
    "heat_vs_control_f1_intertidal": ("F1_In_C", "F1_In_H"),
    "heat_vs_control_f2_intertidal": ("F2_In_C", "F2_In_H"),
    "intertidal_vs_subtidal_f0_control": ("F0_Sub_C", "F0_In_C"),
}

# comparison -> number of gene + tile units tested (pins the harmonized tables).
EXPECTED_UNITS = {
    "heat_vs_control_f0_subtidal": 92748,
    "heat_vs_control_f0_intertidal": 88091,
    "heat_vs_control_f1_intertidal": 88201,
    "heat_vs_control_f2_intertidal": 89225,
    "intertidal_vs_subtidal_f0_control": 82218,
}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def comparisons(study):
    return {c["comparison_id"]: c for c in study["comparisons"]}


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sheet_path(cid: str):
    if cid == "heat_vs_control_f0_subtidal":
        return STUDY_DIR / "methylkit_samplesheet.csv"
    return STUDY_DIR / f"methylkit_samplesheet_{cid}.csv"


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_groups_come_from_library_names(samplesheet):
    """24 runs, 8 groups of 3; condition is <gen>_<habitat>_<C|H> parsed from F0-In-C1 style names."""
    assert len(samplesheet) == 24
    groups: dict[str, int] = {}
    for r in samplesheet:
        m = re.fullmatch(r"(F[012])-(In|Sub)-([CH])[123]", r["sample_id"])
        assert m, r["sample_id"]
        gen, hab, trt = m.groups()
        assert (r["generation"], r["habitat"], r["treatment"]) == (gen, hab, trt)
        assert r["condition"] == f"{gen}_{hab}_{trt}"
        groups[r["condition"]] = groups.get(r["condition"], 0) + 1
    # F1 and F2 descend from the intertidal F0 only.
    assert groups == dict.fromkeys((
        "F0_In_C", "F0_In_H", "F0_Sub_C", "F0_Sub_H",
        "F1_In_C", "F1_In_H", "F2_In_C", "F2_In_H"), 3)


def test_five_prespecified_comparisons(comparisons):
    assert set(comparisons) == set(EXPECTED_COMPARISONS)
    primaries = [c for c, v in comparisons.items() if v.get("meta_analysis_primary")]
    assert primaries == ["heat_vs_control_f0_subtidal"]


@pytest.mark.parametrize("cid", sorted(EXPECTED_COMPARISONS))
def test_methylkit_sheets_code_the_right_groups(cid, samplesheet):
    cond = {r["run_accession"]: r["condition"] for r in samplesheet}
    with open(_sheet_path(cid)) as fh:
        rows = list(csv.DictReader(fh))
    ctrl, trt = EXPECTED_COMPARISONS[cid]
    assert len(rows) == 6
    assert {cond[r["sample_id"]] for r in rows if r["treatment"] == "0"} == {ctrl}
    assert {cond[r["sample_id"]] for r in rows if r["treatment"] == "1"} == {trt}


def test_heat_contrasts_are_stress_responses(comparisons):
    for cid, c in comparisons.items():
        if not cid.startswith("heat_vs_control"):
            continue
        assert c["stressor_standardized"] == "temperature"
        assert c["phenotype_direction"] == "not_applicable"
        assert c["resilience_classification"] == "stress_response"
        assert c["contrast_type"] == "exposure_response"
        assert c["biological_replicates"] == 3


def test_habitat_contrast_is_exposure_only_with_one_population(comparisons):
    c = comparisons["intertidal_vs_subtidal_f0_control"]
    assert c["resilience_classification"] == "exposure_only"
    assert c["contrast_type"] == "exposure_response"
    assert c["biological_replicates"] == 1


def test_directional_and_mbias_settings():
    cfg = CONFIG_PATH.read_text()
    assert "--non_directional" not in cfg
    assert "--ignore 2 --ignore_r2 14 --ignore_3prime 15 --ignore_3prime_r2 1" in cfg
    assert "--score_min L,0,-0.6" in cfg


def test_run_and_harmonized(study, comparisons):
    assert study["analysis_mode"] == "raw_reanalysis"
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed"
    for cid, c in comparisons.items():
        assert (REPO_ROOT / c["results_file"]).exists(), cid
        assert (STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").exists()


@pytest.mark.parametrize("cid", sorted(EXPECTED_UNITS))
def test_null_result_is_recorded(cid, comparisons):
    """No unit reaches q < 0.05 in any comparison."""
    with gzip.open(REPO_ROOT / comparisons[cid]["results_file"], "rt") as fh:
        q = [float(r["qvalue"]) for r in csv.DictReader(fh, delimiter="\t")]
    assert len(q) == EXPECTED_UNITS[cid]
    assert min(q) > 0.05


def test_curation_notes_record_nulls_and_batch_caveat(study):
    notes = study["provenance"]["curation_notes"]
    assert "stress_response nulls at 3 v 3" in notes
    assert "library-batch difference" in notes


def test_library_qc_covers_every_run(samplesheet):
    with open(STUDY_DIR / "library_qc.tsv") as fh:
        qc = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["run_accession"]: r["condition"] for r in qc} == {
        r["run_accession"]: r["condition"] for r in samplesheet}
    for r in qc:
        assert 50 < float(r["unique_mapping_pct"]) < 65
        assert float(r["chh_methylation_pct"]) <= 1.0


def test_fastq_manifest_covers_every_run_as_paired_end(samplesheet):
    with open(STUDY_DIR / "fastq_manifest.tsv") as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}
    assert len(manifest) == 48
    assert all(len(r["md5"]) == 32 for r in manifest)
