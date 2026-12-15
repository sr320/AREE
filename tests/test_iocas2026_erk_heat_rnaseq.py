"""Curation tests for IOCAS2026_ERK_HEAT_RNASEQ.

Gill RNA-seq of ERK-inhibitor or seawater-injected oysters, unheated or after
12 h of heat (PRJNA1244231; no publication). Reanalyzed at full depth, it
FAILED QC under its prespecified rule: every group's replicates vary like
technical replicates (effective n = 1) and a third or more of genes are DE.
These tests pin the design read from ENA and keep the study out of every pool.
"""
from __future__ import annotations

import csv
import json

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "IOCAS2026_ERK_HEAT_RNASEQ"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
COMPARISONS = (
    "heat_12h_vs_0h_seawater",
    "erk_inhibitor_vs_seawater_at_12h_heat",
    "heat_12h_vs_0h_inhibitor",
)
GROUPS = ("ERK_0", "ERK_12", "SW_0", "SW_12")


def _tsv(name):
    with open(STUDY_DIR / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    return _tsv("samplesheet.tsv")


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_samplesheet_is_the_2x2_design_from_the_alias(samplesheet):
    assert len(samplesheet) == 12
    counts: dict[str, int] = {}
    for row in samplesheet:
        counts[row["condition"]] = counts.get(row["condition"], 0) + 1
        injection, heat_h = row["condition"].split("_")
        assert row["sample_id"].startswith(f"{injection}-{heat_h}-")
    assert counts == dict.fromkeys(GROUPS, 3)


def test_failed_qc_keeps_the_study_out_of_every_pool(study):
    assert study["qc_status"] == "failed"
    assert study["analysis_status"] == "in_progress"
    assert "low_replication" in study["quality_flags"]
    assert [c["comparison_id"] for c in study["comparisons"]] == list(COMPARISONS)
    assert not any(c.get("meta_analysis_primary") for c in study["comparisons"])
    assert all(c["results_file"] is None for c in study["comparisons"])


def test_archived_dispersion_qc_records_the_failure():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == set(GROUPS)
    assert all(float(r["median_dispersion"]) < 0.005 for r in rows)
    assert all(r["passes"] == "False" for r in rows)


def test_large_de_share_completes_the_prespecified_failure():
    rows = {r["comparison_id"]: r for r in _tsv("de_share_label_check.tsv")}
    assert set(rows) == set(COMPARISONS)
    assert all(float(r["pct_de"]) > 30 for r in rows.values())
    seawater = rows["heat_12h_vs_0h_seawater"]
    assert int(seawater["hsp70_up"]) > int(seawater["hsp70_down"])


def test_libraries_are_tighter_within_groups_than_between():
    rows = _tsv("library_correlation_qc.tsv")
    within = [float(r["min_r"]) for r in rows if r["group_a"] == r["group_b"]]
    between = [float(r["max_r"]) for r in rows if r["group_a"] != r["group_b"]]
    assert len(within) == 4 and len(between) == 6
    assert min(within) > max(between)


def test_library_qc_flags_no_library():
    rows = _tsv("rrna_fraction_qc.tsv")
    assert len(rows) == 12
    assert all(float(r["percent_mapped"]) > 70 for r in rows)
    assert all(r["excluded"] == "False" for r in rows)


def test_every_run_is_archived_but_none_is_harmonized():
    for cid in COMPARISONS:
        manifest = STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json"
        assert json.loads(manifest.read_text())["comparison_id"] == cid
        assert (STUDY_DIR / f"{STUDY_ID}_{cid}_rnaseq_report.html").exists()
        assert not (STUDY_DIR / f"{STUDY_ID}_{cid}_dge_standardized.tsv").exists()


def test_no_publication_is_attached(study):
    assert study["accessions"]["doi"] is None


def test_fastq_manifest_covers_every_run_as_paired_end(samplesheet):
    manifest = _tsv("fastq_manifest.tsv")
    runs = {r["run_accession"] for r in samplesheet}
    assert {r["run_accession"] for r in manifest} == runs
    assert len(manifest) == 2 * len(runs)
    assert all(len(r["md5"]) == 32 for r in manifest)
