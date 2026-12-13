"""Curation tests for VENKATARAMAN2024_OA_WGBS.

WGBS of C. virginica female gonad and male sperm after 30 days at elevated
pCO2 (PRJNA1089235; Venkataraman et al. 2024). These tests pin the design
parsed from ENA, the per-sex sample sheets, the exposure_only classification,
and the archived reanalysis result: both comparisons are gene/tile-level
nulls, and the harmonized records must keep them as such.
"""
from __future__ import annotations

import csv
import gzip
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "VENKATARAMAN2024_OA_WGBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
FEMALE = "female_gonad_elevated_vs_control"
MALE = "male_sperm_elevated_vs_control"
# comparison -> (units tested, units at q < 0.05)
EXPECTED = {FEMALE: (74571, 0), MALE: (42537, 0)}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _coded(name):
    with open(STUDY_DIR / name) as fh:
        return {r["sample_id"]: r["treatment"] for r in csv.DictReader(fh)}


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_from_ena(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA1089235"
    assert len(samplesheet) == 26
    assert Counter(r["condition"] for r in samplesheet) == {
        "female_control": 8, "female_exposed": 8, "male_control": 4, "male_exposed": 6}


@pytest.mark.parametrize("sheet,sex", [
    ("methylkit_samplesheet.csv", "female"),
    (f"methylkit_samplesheet_{MALE}.csv", "male"),
])
def test_methylkit_sheets_code_one_sex_each(samplesheet, sheet, sex):
    expected = {r["run_accession"]: "1" if r["condition"].endswith("_exposed") else "0"
                for r in samplesheet if r["condition"].startswith(f"{sex}_")}
    assert _coded(sheet) == expected


def test_comparisons_are_exposure_only(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {FEMALE, MALE}
    assert comps[FEMALE].get("meta_analysis_primary") is True
    assert not comps[MALE].get("meta_analysis_primary")
    for c in comps.values():
        assert c["resilience_classification"] == "exposure_only"
        assert c["contrast_type"] == "exposure_response"
        assert c["stressor_standardized"] == "ocean_acidification"
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("cmp", [FEMALE, MALE])
def test_archived_results_are_nulls(study, cmp):
    comp = next(c for c in study["comparisons"] if c["comparison_id"] == cmp)
    path = DATA_DIR.parent / comp["results_file"]
    assert path.name == f"{STUDY_ID}_{cmp}_dmr_standardized.tsv.gz"
    with gzip.open(path, "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    n, n_sig = EXPECTED[cmp]
    assert len(rows) == n
    assert sum(float(r["qvalue"]) < 0.05 for r in rows) == n_sig
    # Every unit keeps an SE and an unadjusted p, so the null can be pooled.
    assert all(r["se_meth_diff_percent"] not in ("", "NA") for r in rows)
    assert all(r["pvalue"] not in ("", "NA") for r in rows)
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{cmp}_workflow_manifest.json").read_text())
    assert manifest["qc_metrics"]["n_standardized_regions"] == n
    assert manifest["parameters"]["bismark_align_args"] == "--non_directional --score_min L,0,-0.6"
    assert manifest["parameters"]["extractor_args"] == "--ignore_3prime 1 --ignore_3prime_r2 1"


# comparison -> (CpGs tested, q <= 0.01, DMLs, hyper, hypo); paper's putative
# DMLs before SNP removal: female 128, male 4,175.
CPG_EXPECTED = {
    FEMALE: (4091822, 334290, 89, 45, 44),
    MALE: (4899026, 314496, 3552, 1900, 1652),
}


@pytest.mark.parametrize("cmp", [FEMALE, MALE])
def test_cpg_methylkit_sensitivity_check(study, cmp):
    """The per-CpG check is archived, matches its DML table, and stays out of evidence."""
    base = STUDY_DIR / "cpg_methylkit" / f"{STUDY_ID}_{cmp}_cpg_methylkit"
    with open(f"{base}_summary.tsv") as fh:
        summary = next(csv.DictReader(fh, delimiter="\t"))
    assert tuple(int(v) for v in summary.values()) == CPG_EXPECTED[cmp]
    with gzip.open(f"{base}_dmls.tsv.gz", "rt") as fh:
        dmls = list(csv.DictReader(fh, delimiter="\t"))
    assert len(dmls) == CPG_EXPECTED[cmp][2]
    assert all(float(r["qvalue"]) <= 0.01 and abs(float(r["meth_diff_percent"])) >= 50 for r in dmls)
    # Not a registered comparison, so never harmonized.
    assert f"{cmp}_cpg_methylkit" not in {c["comparison_id"] for c in study["comparisons"]}
