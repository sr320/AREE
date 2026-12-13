"""Curation tests for ZENG2025_SALINITY_HEMOCYTE.

The third real hard clam (Mercenaria mercenaria) study: hemocytes of adult
clams 72 h after transfer to 5, 15, 25 (control), 35 or 45 ppt, three clams
per group, one clam per library. Only the 5, 15 and 25 ppt groups are
analysed. These tests pin the design keyed on the library names, the
prespecified primary comparison (15 vs 25 ppt, matching
ZENG2024_SALINITY_GILL), the exposure-only classification, the NCBI download
provenance, and that both committed runs are the registered ones
(full-length path, 3 vs 3 clams, reference as fetched).
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "ZENG2025_SALINITY_HEMOCYTE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
PRIMARY = "hyposal_15_vs_25ppt_72h"
SECONDARY = "hyposal_5_vs_25ppt_72h"
LEVELS = {PRIMARY: ("S25", "S15"), SECONDARY: ("S25", "S5")}
ALL_GROUPS = ("S5", "S15", "S25", "S35", "S45")
ANALYSED = ("S5", "S15", "S25")


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def ena_provenance():
    return json.loads((STUDY_DIR / "ena_provenance.json").read_text())


def _manifest(comparison_id):
    path = STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json"
    return json.loads(path.read_text())


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_groups_come_from_library_names_and_agree_with_aliases(samplesheet, ena_provenance):
    """Library names and aliases number replicates differently; salinity always agrees."""
    assert ena_provenance["bioproject"] == "PRJNA1288005"
    assert len(samplesheet) == ena_provenance["n_runs"] == ena_provenance["n_samples"] == 15
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    for row in samplesheet:
        m = re.fullmatch(r"(S(?:5|15|25|35|45))_([0-9])", row["sample_id"])
        assert m, row["sample_id"]
        assert row["condition"] == row["group"] == m.group(1)
        alias = re.fullmatch(r"(5|15|25|35|45)-([0-9])", row["sample_alias"])
        assert alias and f"S{alias.group(1)}" == row["condition"]
        assert row["isolate"] == row["sample_alias"]
        assert row["tissue"] == "hemocyte"


def test_three_distinct_clams_per_group(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == dict.fromkeys(ALL_GROUPS, 3)
    assert len({r["sample_accession"] for r in samplesheet}) == 15
    assert len({r["sample_id"] for r in samplesheet}) == 15


def test_15_ppt_is_primary_and_both_are_exposure_only(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {PRIMARY, SECONDARY}
    assert comps[PRIMARY]["meta_analysis_primary"] is True
    assert not comps[SECONDARY].get("meta_analysis_primary", False)
    for comp in comps.values():
        assert comp["tissue"] == "hemocytes"
        assert comp["life_stage"] == "adult"
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["phenotype"] == "salinity_tolerance"
        assert comp["stressor_standardized"] == "salinity"
        assert comp["exposure_duration"] == "72 h"
        assert comp["sample_size"] == 6 and comp["biological_replicates"] == 3


def test_both_comparisons_have_results(study):
    for comp in study["comparisons"]:
        assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison_id", [PRIMARY, SECONDARY])
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    """Full-length path, no covariates, 3 vs 3 clams, reference as fetched."""
    manifest = _manifest(comparison_id)
    control, treatment = LEVELS[comparison_id]
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["control_levels"] == [control]
    assert manifest["parameters"]["treatment_levels"] == [treatment]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 6
    assert manifest["deseq2_design"]["residual_df"] == 4
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_analysed_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """The 9 S5/S15/S25 runs (18 files) came from NCBI fastq-dump; each has a SHA-256."""
    with open(STUDY_DIR / "fastq_ncbi_provenance.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    runs = {r["run_accession"] for r in samplesheet if r["condition"] in ANALYSED}
    assert len(runs) == 9
    assert len(rows) == 18
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (run, mate) for run in runs for mate in ("1", "2")
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    with open(STUDY_DIR / "replicate_dispersion_qc.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["condition"] for r in rows} == set(ANALYSED)
    assert all(r["passes"] == "True" for r in rows)


def test_undeposited_details_stay_missing_and_caveats_are_recorded(study):
    for comp in study["comparisons"]:
        assert comp["exposure_timing"] is None
    assert {"low_replication", "ambiguous_phenotype_definition"} <= set(study["quality_flags"])
    assert "On/off genes" in study["limitations"]
    assert "Replicate numbering is inconsistent" in study["limitations"]


def test_config_runs_the_full_length_path_with_15_ppt_as_default():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert not re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'S25'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'S15'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
