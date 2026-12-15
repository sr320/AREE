"""Curation tests for MEZZELANI2021_OA_CBZ (PRJNA611904).

Mediterranean mussel digestive gland, control / pH 7.6 / carbamazepine
1 ug/L / both (Mezzelani et al. 2021, Environ Int 146:106269), five pools of
five mussels per group, single-end HiSeq 4000. Three comparisons were
prespecified before download: low pH vs control (primary), low pH on a
carbamazepine background, and carbamazepine vs control.
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "MEZZELANI2021_OA_CBZ"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
PRIMARY = "lowph_vs_control_dg"
LEVELS = {
    PRIMARY: ("CTL", "PH"),
    "lowph_under_cbz_dg": ("CBZ", "CBZ_plusPH"),
    "cbz_vs_control_dg": ("CTL", "CBZ"),
}
STRESSOR = {
    PRIMARY: "ocean_acidification",
    "lowph_under_cbz_dg": "ocean_acidification",
    "cbz_vs_control_dg": "pollutant_exposure",
}
TREATMENT = {"CTL": "CTL", "PH": "ACD", "CBZ": "CBZ", "CBZ_plusPH": "CBZ+ACD"}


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


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_decoded_from_the_sample_aliases(samplesheet, ena_provenance):
    assert ena_provenance["bioproject"] == "PRJNA611904"
    assert len(samplesheet) == ena_provenance["n_runs"] == ena_provenance["n_samples"] == 20
    assert {r["library_layout"] for r in samplesheet} == {"SINGLE"}
    for row in samplesheet:
        m = re.fullmatch(r"(CTL|PH|CBZ|CBZ_plusPH)_([0-9]+)", row["sample_alias"])
        assert m, row["sample_alias"]
        assert row["condition"] == m.group(1)
        assert row["treatment"] == TREATMENT[m.group(1)]


def test_five_pools_of_five_per_group(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == {
        "CTL": 5, "PH": 5, "CBZ": 5, "CBZ_plusPH": 5,
    }
    assert len({r["sample_accession"] for r in samplesheet}) == 20
    assert {r["isolate"] for r in samplesheet} == {"Pool from 5 animals"}
    for cond in TREATMENT:
        reps = {r["biological_replicate"] for r in samplesheet if r["condition"] == cond}
        assert reps == {f"Replicate{i}" for i in range(1, 6)}


def test_comparisons_are_prespecified_and_exposure_only(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    assert comps[PRIMARY]["meta_analysis_primary"] is True
    for cid, comp in comps.items():
        if cid != PRIMARY:
            assert not comp.get("meta_analysis_primary", False)
        assert comp["tissue"] == "digestive_gland"
        assert comp["life_stage"] == "adult"
        assert comp["stressor_standardized"] == STRESSOR[cid]
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["sample_size"] == 10 and comp["biological_replicates"] == 5


def test_species_label_is_flagged_as_unverified(study):
    assert study["species"] == "Mytilus galloprovincialis"
    assert "species_assignment_unverified" in study["quality_flags"]


def test_unread_methods_stay_missing(study):
    for comp in study["comparisons"]:
        assert comp["exposure_duration"] is None
    assert study["accessions"]["doi"] == "10.1016/j.envint.2020.106269"


def test_config_runs_the_single_end_path_with_ph_vs_control_as_default():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'CTL'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'PH'", text, re.M)
    assert re.search(r"genome_assembly\s*=\s*'GCF_965363235.1'", text)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
