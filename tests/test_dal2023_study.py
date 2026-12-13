"""Curation tests for DAL2023_TEMP_ACUTE.

Eastern oyster (Crassostrea virginica) whole-animal RNA-seq of acute
temperature stress, control / high / low, from an unpublished Dalhousie deposit
(PRJNA1052297). Each oyster has two deposited runs, the second a trimmed copy
of the first, so only the first run per oyster is used. These tests pin the
design parsed from the aliases, the duplicate-run rule, the two prespecified
comparisons and the QC tables behind the weak-response note.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "DAL2023_TEMP_ACUTE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
GROUP_SIZES = {"control": 7, "high": 6, "low": 7}

# comparison_id -> (control levels, treatment levels, n)
LEVELS = {
    "high_vs_control": (["control"], ["high"], 13),
    "low_vs_control": (["control"], ["low"], 14),
}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _manifest(comparison_id):
    path = STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json"
    return json.loads(path.read_text())


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_matches_the_aliases():
    rows = _tsv("samplesheet.tsv")
    assert Counter(r["condition"] for r in rows) == GROUP_SIZES
    for row in rows:
        m = re.fullmatch(r"Temp(Control|High|Low)\d", row["sample_alias"])
        assert m and row["condition"] == m.group(1).lower()
        assert row["sample_id"] == row["oyster"] == row["sample_alias"]


def test_only_the_first_run_per_oyster_is_used():
    used = _tsv("samplesheet.tsv")
    dropped = _tsv("duplicate_runs_dropped.tsv")
    assert len(used) == len({r["oyster"] for r in used}) == 20
    assert all(r["run_accession"].startswith("SRR27203") for r in used)
    assert {r["oyster"] for r in dropped} == {r["oyster"] for r in used}
    assert all(r["duplicate_run"].startswith("SRR27673") for r in dropped)
    # A trimmed copy keeps almost every read of the original.
    assert all(0.97 < float(r["ratio"]) < 1.0 for r in dropped)
    manifest_runs = {r["run_accession"] for r in _tsv("fastq_manifest.tsv")}
    assert manifest_runs == {r["run_accession"] for r in used}


def test_comparisons_classes_and_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    assert {cid for cid, c in comps.items() if c.get("meta_analysis_primary")} == {"high_vs_control"}
    for cid, comp in comps.items():
        assert comp["sample_size"] == LEVELS[cid][2]
        assert comp["stressor_standardized"] == "temperature"
        assert comp["phenotype"] == "thermal_tolerance"
        assert comp["tissue"] == "whole_animal"
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert "excluded_samples" not in comp
        assert (REPO_ROOT / comp["results_file"]).exists()


def test_missing_metadata_and_weak_response_stay_flagged(study):
    assert {"ambiguous_phenotype_definition", "unbalanced_design"} <= set(study["quality_flags"])
    assert "not deposited" in study["limitations"]
    assert "hsp_expression_qc.tsv" in study["limitations"]
    assert study["accessions"]["doi"] is None
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison_id", sorted(LEVELS))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    manifest = _manifest(comparison_id)
    control, treatment, n = LEVELS[comparison_id]
    params = manifest["parameters"]
    assert params["tag_seq"] is False and params["single_end"] is False
    assert params["control_levels"] == control
    assert params["treatment_levels"] == treatment
    assert not params.get("exclude_samples")
    design = manifest["deseq2_design"]
    assert design["design"] == "~condition"
    assert design["n_libraries_or_units"] == n
    assert design["residual_df"] == n - 2
    assert manifest["warnings"] == []


def test_qc_tables_cover_every_oyster():
    oysters = {r["sample_id"] for r in _tsv("samplesheet.tsv")}
    rrna = _tsv("rrna_fraction_qc.tsv")
    assert {r["sample_id"] for r in rrna} == oysters
    assert max(float(r["percent_rrna_of_quantified"]) for r in rrna) < 5
    hsp = _tsv("hsp_expression_qc.tsv")
    assert {r["sample_id"] for r in hsp} == oysters
    top2 = sorted(hsp, key=lambda r: -float(r["hsp70_hsp27_cpm"]))[:2]
    assert {r["sample_id"] for r in top2} == {"TempLow5", "TempLow7"}
    disp = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in disp} == set(GROUP_SIZES)
    assert all(r["passes"] == "True" for r in disp)


def test_every_staged_fastq_was_verified():
    rows = _tsv("fastq_staged.tsv")
    assert len(rows) == 40 and len({r["run_accession"] for r in rows}) == 20


def test_config_defaults_to_the_primary():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*control_level\s*=\s*'control'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'high'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
