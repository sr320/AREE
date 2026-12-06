"""Curation tests for VENKATARAMAN2024_OA_RNASEQ.

Total RNA-seq of the same 26 C. virginica oysters as VENKATARAMAN2024_OA_WGBS
(PRJNA1089235; Venkataraman et al. 2024). These tests pin the design parsed
from ENA, the one-to-one pairing with the WGBS animals that lets the two
assays be linked, the shared comparison ids, the exposure_only
classification, and the rRNA exclusion list.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "VENKATARAMAN2024_OA_RNASEQ"
WGBS_ID = "VENKATARAMAN2024_OA_WGBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN_DIR = STUDY_DIR / "run"
RRNA = STUDY_DIR / "GCF_053477285.1-RS_2025_12_rRNA.txt"


def _rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    return _rows(STUDY_DIR / "samplesheet.tsv")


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
    manifest = _rows(STUDY_DIR / "fastq_manifest.tsv")
    assert len(manifest) == 52
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}


def test_pairs_one_to_one_with_wgbs_animals(samplesheet):
    """S<id> here is animal <id> in the WGBS study, in the same group."""
    wgbs = {r["sample_alias"]: r["condition"]
            for r in _rows(DATA_DIR / "studies" / WGBS_ID / "samplesheet.tsv")}
    pairs = {re.sub(r"^S", "", r["sample_alias"]): r["condition"] for r in samplesheet}
    assert pairs == wgbs
    # The two assays never share a run.
    wgbs_runs = {r["run_accession"] for r in _rows(DATA_DIR / "studies" / WGBS_ID / "samplesheet.tsv")}
    assert not wgbs_runs & {r["run_accession"] for r in samplesheet}


def test_comparisons_match_wgbs_and_run_files(study):
    wgbs = yaml.safe_load((STUDIES_DIR / f"{WGBS_ID}.yaml").read_text())
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {c["comparison_id"] for c in wgbs["comparisons"]}
    assert comps["female_gonad_elevated_vs_control"].get("meta_analysis_primary") is True
    for c in comps.values():
        assert c["resilience_classification"] == "exposure_only"
        assert c["contrast_type"] == "exposure_response"
        assert c["stressor_standardized"] == "ocean_acidification"
    run = {r["comparison_id"]: (r["control_level"], r["treatment_level"])
           for r in _rows(RUN_DIR / "comparisons.tsv")}
    assert run == {
        "female_gonad_elevated_vs_control": ("female_control", "female_exposed"),
        "male_sperm_elevated_vs_control": ("male_control", "male_exposed"),
    }
    assert study["genome_assembly"] == wgbs["genome_assembly"] == "GCF_053477285.1"


def test_rrna_exclusion_list():
    lines = RRNA.read_text().splitlines()
    ids = [ln.split("#")[0].strip() for ln in lines if ln.split("#")[0].strip()]
    assert len(ids) == len(set(ids)) == 176
    assert all(i.isdigit() for i in ids)  # NCBI GeneIDs, as in tx2gene.tsv
    assert any("176 of 176 are in tx2gene.tsv" in ln for ln in lines)
