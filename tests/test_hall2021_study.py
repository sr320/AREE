"""Curation tests for HALL2021_COPPER_LARVAE.

California mussel (Mytilus californianus) larvae, 48 h at 0, 3 or 6 ug/L
copper (one container per dose), hand-sorted into normal and abnormal pools
of ~50 larvae (Hall & Gracey 2021, PRJNA688298). These tests pin the design
parsed from the sample aliases, the four prespecified comparisons, the
outlier exclusions (one 0-Normal and one 3-Normal pool, as in the paper),
the library-quality QC behind passed_with_warnings, and that the dose
comparisons stay out of pooling.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "HALL2021_COPPER_LARVAE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
OUTLIERS = {"0-Normal-Rep2", "3-Normal-Rep1"}
DEPOSITED = {
    "cu00_normal": 4, "cu00_abnormal": 3,
    "cu03_normal": 3, "cu03_abnormal": 3,
    "cu06_normal": 3, "cu06_abnormal": 3,
}

# comparison_id -> (control levels, treatment levels, n analysed, covariates,
#                   outliers in its arms)
LEVELS = {
    "abn_vs_norm_3ug": (["cu03_normal"], ["cu03_abnormal"], 5, [], {"3-Normal-Rep1"}),
    "abn_vs_norm_6ug": (["cu06_normal"], ["cu06_abnormal"], 6, [], set()),
    "cu3_vs_cu0": (["cu00_normal", "cu00_abnormal"], ["cu03_normal", "cu03_abnormal"], 11, ["morphology"], OUTLIERS),
    "cu6_vs_cu0": (["cu00_normal", "cu00_abnormal"], ["cu06_normal", "cu06_abnormal"], 12, ["morphology"], {"0-Normal-Rep2"}),
}
DOSE = {"cu3_vs_cu0", "cu6_vs_cu0"}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _manifest(comparison_id):
    path = STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json"
    return json.loads(path.read_text())


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_matches_the_aliases_and_titles(samplesheet):
    assert len(samplesheet) == 19
    assert len({r["run_accession"] for r in samplesheet}) == 19
    for row in samplesheet:
        dose, morph, rep = re.fullmatch(r"([036])-(Normal|Abnormal)-Rep([1-4])", row["sample_alias"]).groups()
        assert row["condition"] == f"cu0{dose}_{morph.lower()}"
        assert row["copper_ug_per_l"] == dose
        assert f"{morph.lower()} larvae exposed to {dose} ug/L copper" in row["deposited_title"]
        assert row["library_layout"] == "SINGLE"
    assert Counter(r["condition"] for r in samplesheet) == DEPOSITED


def test_comparisons_classes_and_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    primaries = {cid for cid, c in comps.items() if c.get("meta_analysis_primary")}
    assert primaries == {"abn_vs_norm_3ug"}
    for cid, comp in comps.items():
        assert comp["sample_size"] == LEVELS[cid][2]
        assert comp["stressor_standardized"] == "pollutant_exposure"
        assert comp["tissue"] == "whole_larva" and comp["life_stage"] == "larva"
        assert (REPO_ROOT / comp["results_file"]).exists()
        if cid in DOSE:
            assert comp["contrast_type"] == "exposure_response"
            assert comp["resilience_classification"] == "exposure_only"
            assert comp["phenotype_direction"] == "not_applicable"
            assert "container" in comp["exclude_from_meta_analysis"]["reason"]
        else:
            assert comp["contrast_type"] == "phenotype_difference_under_exposure"
            assert comp["phenotype"] == "larval_viability"
            assert comp["phenotype_direction"] == "decrease"
            assert "exclude_from_meta_analysis" not in comp


def test_outliers_are_excluded_where_their_groups_are(study):
    for comp in study["comparisons"]:
        excluded = {e["sample_id"] for e in comp.get("excluded_samples", [])}
        assert excluded == LEVELS[comp["comparison_id"]][4]
        for e in comp.get("excluded_samples", []):
            assert "rrna_fraction_qc.tsv" in e["evidence"]
            assert "library_quality_pca.tsv" in e["evidence"]


def test_outliers_are_the_two_most_rrna_rich_libraries():
    rows = _tsv("rrna_fraction_qc.tsv")
    assert len(rows) == 19
    ranked = sorted(rows, key=lambda r: -float(r["percent_rrna_of_quantified"]))
    assert {r["sample_id"] for r in ranked[:2]} == OUTLIERS
    # Report-only table: no rRNA exclusion rule was prespecified.
    assert all(r["excluded"] == "False" for r in rows)


def test_library_quality_table_records_the_exclusions():
    rows = _tsv("library_quality_pca.tsv")
    assert len(rows) == 19
    assert {r["sample_id"] for r in rows if r["excluded"] == "True"} == OUTLIERS
    assert all(r["PC1_after_exclusion"] == "" for r in rows if r["sample_id"] in OUTLIERS)


def test_quality_warning_stays_flagged(study):
    assert study["species"] == "Mytilus californianus"
    assert study["qc_status"] == "passed_with_warnings"
    assert study["analysis_status"] == "harmonized"
    assert {"batch_confounded", "tank_level_replication", "ambiguous_phenotype_definition"} <= set(study["quality_flags"])
    assert "rRNA" in study["limitations"] and "D-hinge" in study["limitations"]


@pytest.mark.parametrize("comparison_id", sorted(LEVELS))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    manifest = _manifest(comparison_id)
    control, treatment, n, covariates, outliers = LEVELS[comparison_id]
    params = manifest["parameters"]
    assert params["single_end"] is True and params["tag_seq"] is False
    assert params["control_levels"] == control
    assert params["treatment_levels"] == treatment
    assert set(params.get("exclude_samples") or []) == (OUTLIERS if outliers else set())
    design = manifest["deseq2_design"]
    assert design["design"] == "~" + " + ".join(covariates + ["condition"])
    assert design["n_libraries_or_units"] == n
    assert design["residual_df"] == n - 2 - len(covariates)
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert len(manifest["warnings"]) == (1 if outliers else 0)


def test_replicate_dispersion_qc_without_the_outliers():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == set(DEPOSITED)
    assert all(r["passes"] == "True" for r in rows)
    assert not any(OUTLIERS & set(r["samples"].split(",")) for r in rows)


def test_every_staged_fastq_was_verified():
    rows = _tsv("fastq_staged.tsv")
    assert len(rows) == 19 and len({r["run_accession"] for r in rows}) == 19


def test_config_defaults_to_the_single_end_primary():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*single_end\s*=\s*true", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'cu03_normal'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'cu03_abnormal'", text, re.M)
    assert re.search(r"^\s*reads\s*=\s*'data/raw/HALL2021_COPPER_LARVAE/SRR\*\.fastq\.gz'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
