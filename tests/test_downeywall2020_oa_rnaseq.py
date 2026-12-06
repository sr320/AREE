"""Curation tests for DOWNEYWALL2020_OA_RNASEQ.

RNA-seq of C. virginica mantle edge after 9 or 80 days at control or high
pCO2 (PRJNA594029; Downey-Wall et al. 2020). These tests pin the design
parsed from ENA against the authors' metadata (tank, shelf, site), the
prespecified comparisons and their run file, and the primary.
"""
from __future__ import annotations

import csv
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "DOWNEYWALL2020_OA_RNASEQ"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN_DIR = STUDY_DIR / "run"

GROUPS = {"control_d9": 6, "control_d80": 6, "oa_d9": 6, "oa_d80": 6}
# comparison: (control level, treatment level, primary)
EXPECTED = {
    "oa_vs_control_d80": ("control_d80", "oa_d80", True),
    "oa_vs_control_d9": ("control_d9", "oa_d9", False),
}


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


def test_design_matches_deposit_and_authors(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA594029"
    assert Counter(r["condition"] for r in samplesheet) == GROUPS
    for r in samplesheet:
        # Deposited BioSample attributes agree with the authors' metadata.
        assert r["pco2"] == ("2600 uatm" if r["pco2_group"] == "oa" else "500 uatm")
        assert r["exposure_day"] == r["day"][1:]
        assert r["condition"] == f"{r['pco2_group']}_{r['day']}"
        assert r["sample_alias"] == f"AE17_{r['sample_id'].split('_')[1]}"
    manifest = _rows(STUDY_DIR / "fastq_manifest.tsv")
    assert len(manifest) == 48
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}


def test_oysters_are_near_tank_level_replicates(samplesheet):
    """One oyster per tank in every cell except control day 80 (two from tank 5)."""
    for cond in GROUPS:
        tanks = Counter(r["tank_id"] for r in samplesheet if r["condition"] == cond)
        if cond == "control_d80":
            assert tanks["5"] == 2 and len(tanks) == 5
        else:
            assert len(tanks) == 6 and set(tanks.values()) == {1}
    # Shelf is nested in treatment.
    shelves = {g: {r["shelf"] for r in samplesheet if r["pco2_group"] == g} for g in ("control", "oa")}
    assert shelves == {"control": {"1", "2"}, "oa": {"4", "6"}}


def test_comparisons_match_run_file(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(EXPECTED)
    run = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons.tsv")}
    assert set(run) == set(EXPECTED)
    for cid, (control, treatment, primary) in EXPECTED.items():
        assert (run[cid]["control_level"], run[cid]["treatment_level"]) == (control, treatment)
        assert not run[cid]["covariates"]
        c = comps[cid]
        assert c["contrast_type"] == "exposure_response"
        assert c["resilience_classification"] == "exposure_only"
        assert c["stressor_standardized"] == "ocean_acidification"
        assert c["tissue"] == "mantle"
        assert bool(c.get("meta_analysis_primary")) is primary
        assert c["sample_size"] == GROUPS[control] + GROUPS[treatment]
        assert c["biological_replicates"] == min(GROUPS[control], GROUPS[treatment])


def test_config_defaults_to_the_primary():
    text = (STUDY_DIR.parent.parent.parent / "config" / f"{STUDY_ID}.config").read_text()
    assert "comparison_id = 'oa_vs_control_d80'" in text
    assert "control_level   = 'control_d80'" in text
    assert "treatment_level = 'oa_d80'" in text
