"""Curation tests for PROESTOU2020_DERMO_FAM.

Eastern oyster (Crassostrea virginica) mantle RNA-seq after Perkinsus marinus
injection in two ABC/VIMS 2014 full-sib families, 266 (Dermo-resistant) and
242 (susceptible), sampled 36 h, 7 d and 28 d after injection, 5-6 oysters
per family x treatment x time point, sequenced in two batches (Proestou &
Sullivan 2020, PRJNA590205). These tests pin the design parsed from the
BioSamples, the ten prespecified comparisons and their classes and primaries,
the batch (and time) covariates in every committed run, the replicate
dispersion gate, and that the family-level confounding stays flagged.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "PROESTOU2020_DERMO_FAM"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
TIMES = ("h36", "d07", "d28")
GROUPS = {f"F{fam}_{trt}_{tp}" for fam in (242, 266) for trt in ("control", "injected") for tp in TIMES}


def _all(prefix):
    return [f"{prefix}_{tp}" for tp in TIMES]


# comparison_id -> (control levels, treatment levels, n, covariates)
LEVELS = {
    "f242_injected_vs_control": (_all("F242_control"), _all("F242_injected"), 32, ["batch", "timepoint"]),
    "f266_injected_vs_control": (_all("F266_control"), _all("F266_injected"), 30, ["batch", "timepoint"]),
    "f266_vs_f242_control": (_all("F242_control"), _all("F266_control"), 32, ["batch", "timepoint"]),
    "f266_vs_f242_injected": (_all("F242_injected"), _all("F266_injected"), 30, ["batch", "timepoint"]),
}
for _fam in (242, 266):
    for _tp in TIMES:
        _n = 11 if (_fam, _tp) in {(242, "d07"), (242, "d28")} else 10
        LEVELS[f"f{_fam}_injected_vs_control_{_tp}"] = (
            [f"F{_fam}_control_{_tp}"], [f"F{_fam}_injected_{_tp}"], _n, ["batch"])

PRIMARIES = {"f242_injected_vs_control", "f266_vs_f242_control", "f266_vs_f242_injected"}
FAMILY_CONTRASTS = {
    "f266_vs_f242_control": "baseline_phenotype_difference",
    "f266_vs_f242_injected": "phenotype_difference_under_exposure",
}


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
    assert len(samplesheet) == 62
    assert len({r["sample_accession"] for r in samplesheet}) == 62
    dates = {"h36": "2015-06-26", "d07": "2015-07-01", "d28": "2015-07-22"}
    for row in samplesheet:
        fam = row["family"]
        assert row["condition"] == f"{fam}_{row['treatment']}_{row['timepoint']}"
        assert row["breed"].endswith(fam[1:])
        assert row["sample_alias"].startswith({"F242": "DA", "F266": "LB"}[fam])
        assert row["collection_date"] == dates[row["timepoint"]]


def test_five_or_six_oysters_per_cell_with_both_batches(samplesheet):
    cells = Counter(r["condition"] for r in samplesheet)
    assert set(cells) == GROUPS
    assert {c for c, n in cells.items() if n == 6} == {"F242_control_d07", "F242_control_d28"}
    assert set(cells.values()) == {5, 6}
    for cond in GROUPS:
        assert {r["batch"] for r in samplesheet if r["condition"] == cond} == {"b2015", "b2017"}


def test_comparisons_classes_and_primaries(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    for cid, comp in comps.items():
        assert comp["sample_size"] == LEVELS[cid][2]
        assert comp["stressor_standardized"] == "pathogen_challenge"
        assert comp["tissue"] == "mantle"
        assert bool(comp.get("meta_analysis_primary", False)) is (cid in PRIMARIES)
        assert (REPO_ROOT / comp["results_file"]).exists()
        if cid in FAMILY_CONTRASTS:
            assert comp["contrast_type"] == FAMILY_CONTRASTS[cid]
            assert comp["phenotype"] == "disease_resistance"
            assert comp["resilience_classification"] == "resilience"
            assert comp["phenotype_direction"] == "increase"
        else:
            assert comp["contrast_type"] == "exposure_response"
            assert comp["phenotype"] == "disease_susceptibility"
            assert comp["resilience_classification"] == "disease"


def test_family_confounding_stays_flagged(study):
    assert study["species"] == "Crassostrea virginica"
    assert "family_level_replication" in study["quality_flags"]
    assert "266 (Dermo-resistant)" in study["strain_or_population"]
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison_id", sorted(LEVELS))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    """Paired-end, batch (+ time point when pooled), arms as registered."""
    manifest = _manifest(comparison_id)
    control, treatment, n, covariates = LEVELS[comparison_id]
    params = manifest["parameters"]
    assert params["tag_seq"] is False and params["single_end"] is False
    assert params["control_levels"] == control
    assert params["treatment_levels"] == treatment
    design = manifest["deseq2_design"]
    assert design["design"] == "~" + " + ".join(covariates + ["condition"])
    assert design["covariates_used"] == covariates
    assert design["n_libraries_or_units"] == n
    # intercept + batch + condition, plus two time-point terms when pooled
    assert design["residual_df"] == n - 3 - (2 if "timepoint" in covariates else 0)
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_replicate_dispersion_qc_passes():
    with open(STUDY_DIR / "replicate_dispersion_qc.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["condition"] for r in rows} == GROUPS
    assert all(r["passes"] == "True" for r in rows)


def test_every_staged_fastq_was_verified():
    with open(STUDY_DIR / "fastq_staged.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 124 and len({r["file"] for r in rows}) == 124


def test_config_defaults_to_the_susceptible_familys_pooled_response():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*covariates\s*=\s*'batch,timepoint'", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'F242_control_h36,F242_control_d07,F242_control_d28'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'F242_injected_h36,F242_injected_d07,F242_injected_d28'",
                     text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
