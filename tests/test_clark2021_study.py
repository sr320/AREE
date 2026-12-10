"""Curation tests for CLARK2021_HEAT_GREENLAND.

The first real mussel study: Greenland Mytilus edulis gill, a 2 h heat shock at
32 C against in-situ subtidal controls (primary) and against 22 C. These tests
pin the design read from ENA and ArrayExpress, the species-identity rule for
the M. edulis complex, the prespecified comparisons, and the two runs that
produced the committed results.
"""
from __future__ import annotations

import csv
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "CLARK2021_HEAT_GREENLAND"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN = {"heat_32c_vs_subtidal_control": (9, 7), "heat_32c_vs_22c": (9, 7),
       "inner_fjord_warm_day_vs_subtidal_control": (10, 8)}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_five_groups_one_library_per_mussel(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == {
        "collected_from_outer_fjord_none": 5,
        "collected_from_inner_fjord_on_warm_day_none": 5,
        "collected_from_outer_fjord_on_warm_day_none": 5,
        "collected_from_outer_fjord_warmed_to_22_degrees": 5,
        "collected_from_outer_fjord_warmed_to_32_degrees": 4,
    }
    assert len({r["sample_accession"] for r in samplesheet}) == 24
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}


def test_species_identity_is_declared_and_flagged(study):
    """M. edulis is in the hybridizing complex; collection site is not genotyping."""
    assert study["species_identity"]["basis"] == "collection_site"
    assert "species_assignment_unverified" in study["quality_flags"]


def test_one_primary_exposure_comparison(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert [cid for cid, c in comps.items() if c.get("meta_analysis_primary")] == ["heat_32c_vs_22c"]
    for c in comps.values():
        assert c["phenotype"] == "thermal_tolerance" and c["tissue"] == "gill"
        assert c["resilience_classification"] == "stress_response"
        assert c["contrast_type"] == "exposure_response"


@pytest.mark.parametrize("cid", RUN)
def test_each_run_is_the_one_registered(study, cid):
    comp = {c["comparison_id"]: c for c in study["comparisons"]}[cid]
    assert (REPO_ROOT / comp["results_file"]).exists()
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").read_text())
    assert manifest["parameters"]["tag_seq"] is False
    n_lib, df = RUN[cid]
    assert manifest["deseq2_design"]["n_libraries_or_units"] == n_lib
    assert manifest["deseq2_design"]["residual_df"] == df
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["reference"]["genome_assembly"] == "GCF_963676685.1"
    assert manifest["warnings"] == []


def test_replicate_dispersion_qc_passes():
    with open(STUDY_DIR / "replicate_dispersion_qc.tsv", encoding="utf-8") as fh:
        rows = {r["condition"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert set(rows) == {"collected_from_outer_fjord_none", "collected_from_outer_fjord_warmed_to_22_degrees",
                         "collected_from_outer_fjord_warmed_to_32_degrees",
                         "collected_from_inner_fjord_on_warm_day_none"}
    assert all(r["passes"] == "True" for r in rows.values())


def test_all_comparisons_run_and_harmonized(study):
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"
    for c in study["comparisons"]:
        assert (REPO_ROOT / c["results_file"]).exists()


def _sig(cid):
    with open(STUDY_DIR / f"{STUDY_ID}_{cid}_dge_standardized.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    sig = [r for r in rows if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05]
    return len(rows), sig


def test_inner_fjord_result_counts():
    n, sig = _sig("inner_fjord_warm_day_vs_subtidal_control")
    assert n == 35040
    assert len(sig) == 1011
    assert sum(float(r["log2FoldChange"]) > 0 for r in sig) == 564
    assert sum(abs(float(r["log2FoldChange"])) >= 10 for r in sig) == 34


def test_post_hoc_primary_switch_is_recorded():
    """The primary moved off the field-vs-lab confounded contrast, and says so."""
    text = STUDY_PATH.read_text()
    assert "PRIMARY SWITCHED AFTER SEEING RESULTS" in text
    config = (REPO_ROOT / "config" / f"{STUDY_ID}.config").read_text()
    assert "comparison_id = 'heat_32c_vs_22c'" in config
    assert "control_level   = 'collected_from_outer_fjord_warmed_to_22_degrees'" in config


def test_ncbi_provenance_covers_the_inner_fjord_libraries():
    with open(STUDY_DIR / "fastq_ncbi_provenance.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 20
    assert {r["run_accession"] for r in rows} == {f"ERR48591{i}" for i in range(39, 49)}
    for r in rows:
        assert 2 * int(r["read_count_observed"]) == int(r["read_count_expected"])
        assert len(r["sha256"]) == 64


def test_library_composition_mitochondria_are_edulis_type():
    with open(STUDY_DIR / "library_composition_qc.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))
    assert len(rows) == 10
    for r in rows:
        assert float(r["trossulus_share_of_edulis"]) < 0.1
    males = {r["run_accession"] for r in rows if r["male_type_present"] == "yes"}
    assert males == {"ERR4859144", "ERR4859146", "ERR4859148"}
