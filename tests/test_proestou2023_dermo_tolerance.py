"""Curation tests for PROESTOU2023_DERMO_TOLERANCE.

Poly(A) RNA-seq of C. virginica mantle 7 days after Perkinsus marinus
injection: four ABC/VIMS 2017 families (84, 89 tolerant; 90, 120 sensitive)
x four doses (PRJNA894694; Proestou et al. 2023). These tests pin the design
parsed from ENA against the paper's Table 1, the tolerance labels, the
prespecified comparisons and their run file, and the primaries.
"""
from __future__ import annotations

import csv
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "PROESTOU2023_DERMO_TOLERANCE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN_DIR = STUDY_DIR / "run"

FAMILIES = {"F084": "tolerant", "F089": "tolerant", "F090": "sensitive", "F120": "sensitive"}
ALIAS_PREFIX = {"A": "F084", "B": "F089", "C": "F090", "I": "F120"}
# Paper Table 1: samples per family and dose.
TABLE1 = {f"{f}_{d}": 4 for f in FAMILIES for d in ("d6", "d7", "d8")}
TABLE1.update({f"{f}_ctl": 3 for f in FAMILIES})
TABLE1["F089_d7"] = 5

# comparison: (control levels, treatment levels, covariates, contrast_type, primary)
EXPECTED = {
    "tolerant_vs_sensitive_d8": ("F090_d8,F120_d8", "F084_d8,F089_d8", "",
                                 "phenotype_difference_under_exposure", True),
    "tolerant_vs_sensitive_control": ("F090_ctl,F120_ctl", "F084_ctl,F089_ctl", "",
                                      "baseline_phenotype_difference", True),
    "sensitive_d8_vs_control": ("F090_ctl,F120_ctl", "F090_d8,F120_d8", "family",
                                "exposure_response", True),
    "tolerant_d8_vs_control": ("F084_ctl,F089_ctl", "F084_d8,F089_d8", "family",
                               "exposure_response", False),
    "f084_vs_f090_d8": ("F090_d8", "F084_d8", "", "phenotype_difference_under_exposure", False),
    "f089_vs_f090_d8": ("F090_d8", "F089_d8", "", "phenotype_difference_under_exposure", False),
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


def test_design_matches_paper_table1(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA894694"
    assert len(samplesheet) == 61
    assert Counter(r["condition"] for r in samplesheet) == TABLE1
    manifest = _rows(STUDY_DIR / "fastq_manifest.tsv")
    assert len(manifest) == 122
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}


def test_labels_agree_with_alias_and_paper(samplesheet):
    for r in samplesheet:
        assert ALIAS_PREFIX[r["sample_alias"][0]] == r["family"]
        assert r["phenotype_group"] == FAMILIES[r["family"]]
        assert r["condition"] == f"{r['family']}_{r['dose']}"
        assert r["tissue"] == "mantle"
    design = _rows(STUDY_DIR / "design.tsv")
    assert len(design) == 61
    for d in design:
        # Title and Treatment attribute were cross-checked when design.tsv was built.
        assert d["family"][1:].lstrip("0") in d["sample_title"]
        assert d["treatment_deposited"] in d["sample_title"]


def test_comparisons_match_run_file(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(EXPECTED)
    run = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons.tsv")}
    assert set(run) == set(EXPECTED)
    for cid, (control, treatment, cov, ctype, primary) in EXPECTED.items():
        assert (run[cid]["control_level"], run[cid]["treatment_level"]) == (control, treatment)
        assert (run[cid]["covariates"] or "") == cov
        c = comps[cid]
        assert c["contrast_type"] == ctype
        assert bool(c.get("meta_analysis_primary")) is primary
        assert c["stressor_standardized"] == "pathogen_challenge"
        assert c["tissue"] == "mantle"


def test_one_primary_per_contrast_type(study):
    primaries = Counter(c["contrast_type"] for c in study["comparisons"] if c.get("meta_analysis_primary"))
    assert primaries == {"phenotype_difference_under_exposure": 1,
                         "baseline_phenotype_difference": 1, "exposure_response": 1}


def test_sample_sizes_match_the_sheet(study, samplesheet):
    n = Counter(r["condition"] for r in samplesheet)
    run = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons.tsv")}
    for c in study["comparisons"]:
        r = run[c["comparison_id"]]
        nc = sum(n[x] for x in r["control_level"].split(","))
        nt = sum(n[x] for x in r["treatment_level"].split(","))
        assert c["sample_size"] == nc + nt
        assert c["biological_replicates"] == min(nc, nt)


def test_phenotype_classes(study):
    for c in study["comparisons"]:
        if c["contrast_type"] == "exposure_response":
            assert (c["phenotype"], c["resilience_classification"]) == ("disease_susceptibility", "disease")
        else:
            # Tolerant families are always the treatment arm.
            assert (c["phenotype"], c["phenotype_direction"], c["resilience_classification"]) == (
                "disease_resistance", "increase", "resilience")
    assert "family_level_replication" in study["quality_flags"]
    assert "not parasite-free" in study["limitations"]


def test_config_defaults_to_the_primary():
    text = (STUDY_DIR.parent.parent.parent / "config" / f"{STUDY_ID}.config").read_text()
    assert "comparison_id = 'tolerant_vs_sensitive_d8'" in text
    assert "control_level   = 'F090_d8,F120_d8'" in text
    assert "treatment_level = 'F084_d8,F089_d8'" in text
