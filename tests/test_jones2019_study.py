"""Curation tests for JONES2019_TEMP_SALINITY.

Eastern oyster (Crassostrea virginica) gill RNA-seq from Sister Lake, LA,
held 4 weeks at 20 or 30 C x 25, 15 or 7 PSU (Jones, Johnson & Kelly 2019,
PRJNA508205). The 15 and 25 PSU oysters (2015 cohort) are paired-end, the
7 PSU oysters (2017 cohort) single-end, so 7 PSU comparisons use a read-1
quantification of all 24 libraries. These tests pin the design parsed from
the sample aliases, the ten prespecified comparisons, their track and
covariates, the exclusion of the rRNA-contaminated library oyster1_W_H, the
replicate dispersion gate, and that the cohort confound stays out of pooling.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "JONES2019_TEMP_SALINITY"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
GROUPS = {f"t{t}_s{s}" for t in (20, 30) for s in ("07", "15", "25")}
EXCLUDED = "oyster1_W_H"

# Deposited aliases per group: one WH alias is a WM oyster (label error).
DEPOSITED = {**dict.fromkeys(GROUPS, 4), "t30_s25": 5, "t30_s15": 3}

# comparison_id -> (control levels, treatment levels, n analysed, covariates,
#                   single_end, oyster1_W_H excluded)
LEVELS = {
    "heat_30c_vs_20c": (["t20_s15", "t20_s25"], ["t30_s15", "t30_s25"], 15, ["salinity"], False, True),
    "heat_30c_vs_20c_s25": (["t20_s25"], ["t30_s25"], 8, [], False, True),
    "heat_30c_vs_20c_s15": (["t20_s15"], ["t30_s15"], 7, [], False, False),
    "sal_15_vs_25_20c": (["t20_s25"], ["t20_s15"], 8, [], False, False),
    "sal_15_vs_25_30c": (["t30_s25"], ["t30_s15"], 7, [], False, True),
    "heat_30c_vs_20c_s07": (["t20_s07"], ["t30_s07"], 8, [], True, False),
    "sal_7_vs_25_20c": (["t20_s25"], ["t20_s07"], 8, [], True, False),
    "sal_7_vs_15_20c": (["t20_s15"], ["t20_s07"], 8, [], True, False),
    "sal_7_vs_25_30c": (["t30_s25"], ["t30_s07"], 8, [], True, True),
    "sal_7_vs_15_30c": (["t30_s15"], ["t30_s07"], 7, [], True, False),
}
# 7 PSU vs 15/25 PSU: salinity is confounded with the 2017 cohort and layout.
COHORT_CONFOUNDED = {"sal_7_vs_25_20c", "sal_7_vs_15_20c", "sal_7_vs_25_30c", "sal_7_vs_15_30c"}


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


def test_design_matches_the_aliases(samplesheet):
    assert len(samplesheet) == 24
    assert len({r["sample_accession"] for r in samplesheet}) == 24
    temp = {"W": "t30", "C": "t20"}
    sal = {"H": "s25", "M": "s15", "L": "s07"}
    for row in samplesheet:
        _, w, h = row["sample_alias"].split("_")
        assert row["condition"] == f"{temp[w]}_{sal[h]}"
        assert row["tissue"] == "gill"
        # 7 PSU oysters: 2017 cohort, single-end; 15/25 PSU: 2015, paired.
        low = sal[h] == "s07"
        assert row["layout"] == ("SINGLE" if low else "PAIRED")
        assert row["cohort"] == ("c2017" if low else "c2015")


def test_deposited_group_sizes_carry_the_label_error(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == DEPOSITED


def test_comparisons_classes_and_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    primaries = {cid for cid, c in comps.items() if c.get("meta_analysis_primary")}
    assert primaries == {"heat_30c_vs_20c"}
    for cid, comp in comps.items():
        assert comp["sample_size"] == LEVELS[cid][2]
        assert comp["stressor_standardized"] == ("temperature" if cid.startswith("heat") else "salinity")
        assert comp["phenotype"] == ("thermal_tolerance" if cid.startswith("heat") else "salinity_tolerance")
        assert comp["tissue"] == "gill"
        assert comp["phenotype_direction"] == "not_applicable"
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert (REPO_ROOT / comp["results_file"]).exists()
        if cid in COHORT_CONFOUNDED:
            assert len(comp["exclude_from_meta_analysis"]["reason"]) >= 20
        else:
            assert "exclude_from_meta_analysis" not in comp


def test_contaminated_library_is_excluded_where_its_group_is(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    for cid, comp in comps.items():
        excluded = [e["sample_id"] for e in comp.get("excluded_samples", [])]
        assert excluded == ([EXCLUDED] if LEVELS[cid][5] else [])
        for e in comp.get("excluded_samples", []):
            assert "rrna_fraction_qc.tsv" in e["evidence"]


def test_rrna_rule_picks_only_the_excluded_library():
    rows = _tsv("rrna_fraction_qc.tsv")
    assert Counter(r["track"] for r in rows) == {"paired": 16, "read1": 24}
    over = {r["sample_id"] for r in rows if float(r["percent_rrna_of_quantified"]) > 50}
    assert over == {EXCLUDED}
    # The prespecified mapping-rate rule would have excluded nothing.
    assert min(float(r["percent_mapped"]) for r in rows) > 50


def test_confounds_stay_flagged(study):
    assert study["species"] == "Crassostrea virginica"
    assert {"batch_confounded", "unbalanced_design"} <= set(study["quality_flags"])
    assert "2017" in study["limitations"] and "rRNA" in study["limitations"]
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison_id", sorted(LEVELS))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    """Track (paired or read 1), covariates, arms and exclusion as registered."""
    manifest = _manifest(comparison_id)
    control, treatment, n, covariates, single_end, excluded = LEVELS[comparison_id]
    params = manifest["parameters"]
    assert params["tag_seq"] is False
    assert params["single_end"] is single_end
    assert params["control_levels"] == control
    assert params["treatment_levels"] == treatment
    assert (params.get("exclude_samples") or []) == ([EXCLUDED] if excluded else [])
    design = manifest["deseq2_design"]
    assert design["design"] == "~" + " + ".join(covariates + ["condition"])
    assert design["covariates_used"] == covariates
    assert design["n_libraries_or_units"] == n
    # intercept + condition, plus one salinity term when pooled
    assert design["residual_df"] == n - 2 - len(covariates)
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    expected_warnings = (
        [f"samples_excluded_by_curation: {EXCLUDED} (see the study registry for the reason)"]
        if excluded else []
    )
    assert manifest["warnings"] == expected_warnings


@pytest.mark.parametrize(
    "filename, groups",
    [("replicate_dispersion_qc.tsv", GROUPS),
     ("replicate_dispersion_qc_paired.tsv", {g for g in GROUPS if not g.endswith("s07")})],
)
def test_replicate_dispersion_qc_passes_without_the_excluded_library(filename, groups):
    rows = _tsv(filename)
    assert {r["condition"] for r in rows} == groups
    assert all(r["passes"] == "True" for r in rows)
    assert not any(EXCLUDED in r["samples"].split(",") for r in rows)


def test_every_staged_fastq_was_verified():
    rows = _tsv("fastq_staged.tsv")
    # 8 single-end + 16 paired-end runs
    assert len(rows) == 40 and len({r["file"] for r in rows}) == 40
    assert len({r["run_accession"] for r in rows}) == 24


def test_config_defaults_to_the_paired_heat_primary():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*covariates\s*=\s*null", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'t20_s15,t20_s25'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'t30_s15,t30_s25'", text, re.M)
    assert re.search(r"^\s*reads\s*=\s*'data/raw/JONES2019_TEMP_SALINITY/SRR\*_\{1,2\}\.fastq\.gz'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
