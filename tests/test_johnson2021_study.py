"""Curation tests for JOHNSON2021_TEMP_POP.

Eastern oyster (Crassostrea virginica) gill RNA-seq from New Brunswick (NB)
and Louisiana (LA) oysters acclimated at 10, 20 and 30 C, 4 per population x
temperature (Johnson et al. 2021, PRJNA719567). The 10 C libraries are
single-end and the 20/30 C libraries paired-end, so 10 C comparisons use a
read-1 quantification of all 24 libraries. These tests pin the design parsed
from the BioSamples, the nine prespecified comparisons, their track (paired or
read 1), covariates and classes, the replicate dispersion gate, and that the
layout and age confounds stay flagged and out of pooling.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "JOHNSON2021_TEMP_POP"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
GROUPS = {f"{pop}_t{t}" for pop in ("LA", "NB") for t in (10, 20, 30)}
AGES = {"LA": "1.5 year", "NB": "6 year"}

# comparison_id -> (control levels, treatment levels, n, covariates, single_end)
LEVELS = {
    "heat_30c_vs_20c": (["LA_t20", "NB_t20"], ["LA_t30", "NB_t30"], 16, ["population"], False),
    "la_heat_30c_vs_20c": (["LA_t20"], ["LA_t30"], 8, [], False),
    "nb_heat_30c_vs_20c": (["NB_t20"], ["NB_t30"], 8, [], False),
    "la_vs_nb_20c": (["NB_t20"], ["LA_t20"], 8, [], False),
    "la_vs_nb_30c": (["NB_t30"], ["LA_t30"], 8, [], False),
    "cold_10c_vs_20c": (["LA_t20", "NB_t20"], ["LA_t10", "NB_t10"], 16, ["population"], True),
    "la_cold_10c_vs_20c": (["LA_t20"], ["LA_t10"], 8, [], True),
    "nb_cold_10c_vs_20c": (["NB_t20"], ["NB_t10"], 8, [], True),
    "la_vs_nb_10c": (["NB_t10"], ["LA_t10"], 8, [], True),
}
# Populations the paper finds physiologically alike: not a resilience
# contrast, so the least-claiming type, and kept out of pooling.
POPULATION_CONTRASTS = {"la_vs_nb_20c", "la_vs_nb_30c", "la_vs_nb_10c"}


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


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_matches_the_biosamples(samplesheet):
    assert len(samplesheet) == 24
    assert len({r["sample_accession"] for r in samplesheet}) == 24
    for row in samplesheet:
        pop, temp = row["population"], row["temperature"]
        assert row["condition"] == f"{pop}_{temp}"
        assert row["sample_alias"] == row["sample_id"] == f"{pop}_{temp[1:]}_{row['replicate']}"
        assert row["tissue"] == "gill"
        # Age follows population; layout follows temperature.
        assert row["age"] == AGES[pop]
        assert row["layout"] == ("SINGLE" if temp == "t10" else "PAIRED")


def test_four_oysters_per_cell(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == dict.fromkeys(GROUPS, 4)


def test_comparisons_classes_and_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    primaries = {cid for cid, c in comps.items() if c.get("meta_analysis_primary")}
    assert primaries == {"heat_30c_vs_20c"}
    for cid, comp in comps.items():
        assert comp["sample_size"] == LEVELS[cid][2]
        assert comp["stressor_standardized"] == "temperature"
        assert comp["tissue"] == "gill"
        assert comp["phenotype"] == "thermal_tolerance"
        assert comp["phenotype_direction"] == "not_applicable"
        assert comp["resilience_classification"] == "exposure_only"
        assert (REPO_ROOT / comp["results_file"]).exists()
        assert comp["contrast_type"] == "exposure_response"
        if cid in POPULATION_CONTRASTS:
            assert len(comp["exclude_from_meta_analysis"]["reason"]) >= 20
        else:
            assert "exclude_from_meta_analysis" not in comp


def test_confounds_stay_flagged(study):
    assert study["species"] == "Crassostrea virginica"
    assert {"batch_confounded", "ambiguous_phenotype_definition"} <= set(study["quality_flags"])
    assert "single-end" in study["limitations"] and "age" in study["limitations"]
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison_id", sorted(LEVELS))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    """Track (paired or read 1), covariates and arms as registered."""
    manifest = _manifest(comparison_id)
    control, treatment, n, covariates, single_end = LEVELS[comparison_id]
    params = manifest["parameters"]
    assert params["tag_seq"] is False
    assert params["single_end"] is single_end
    assert params["control_levels"] == control
    assert params["treatment_levels"] == treatment
    design = manifest["deseq2_design"]
    assert design["design"] == "~" + " + ".join(covariates + ["condition"])
    assert design["covariates_used"] == covariates
    assert design["n_libraries_or_units"] == n
    # intercept + condition, plus one population term when pooled
    assert design["residual_df"] == n - 2 - len(covariates)
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


@pytest.mark.parametrize(
    "filename, groups",
    [("replicate_dispersion_qc.tsv", GROUPS),
     ("replicate_dispersion_qc_paired.tsv", {g for g in GROUPS if not g.endswith("t10")})],
)
def test_replicate_dispersion_qc_passes(filename, groups):
    with open(STUDY_DIR / filename, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["condition"] for r in rows} == groups
    assert all(r["passes"] == "True" for r in rows)


def test_every_staged_fastq_was_verified():
    with open(STUDY_DIR / "fastq_staged.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    # 8 single-end + 16 paired-end runs
    assert len(rows) == 40 and len({r["file"] for r in rows}) == 40
    assert len({r["run_accession"] for r in rows}) == 24


def test_config_defaults_to_the_paired_heat_primary():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*covariates\s*=\s*null", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'LA_t20,NB_t20'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'LA_t30,NB_t30'", text, re.M)
    assert re.search(r"^\s*reads\s*=\s*'data/raw/JOHNSON2021_TEMP_POP/SRR\*_\{1,2\}\.fastq\.gz'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
