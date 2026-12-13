"""Curation tests for TIMMINS2025_OA_PARENTAL.

Manila clam parental OA priming: eggs from 15 low-pH-primed and 15
ambient-pH females, one library each (PRJNA1289209, no publication yet).
These tests pin the species (the deposit is Ruditapes philippinarum, not the
template's oyster), the design read from the sample titles, the one sample
whose alias disagrees with its title, the single prespecified comparison
and its direction, and the caveats that keep the unpublished design visible.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "TIMMINS2025_OA_PARENTAL"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
COMPARISON = "lowph_vs_ambient_maternal_eggs"


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_species_is_manila_clam(study):
    assert study["species"] == "Ruditapes philippinarum"
    assert study["genome_assembly"] == "ASM2657151v2"


def test_design_is_read_from_the_sample_titles(samplesheet):
    provenance = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert provenance["bioproject"] == "PRJNA1289209"
    assert provenance["run_labels"]["field"] == "sample_title"
    assert len(samplesheet) == provenance["n_runs"] == provenance["n_samples"] == 30
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    for row in samplesheet:
        m = re.fullmatch(r"Manila_(ambientpH|lowpH)_(\d+)", row["sample_id"])
        assert m, row["sample_id"]
        assert row["condition"] == row["ph"] == m.group(1)
        assert row["tissue"] == f"{row['sample_id']}_eggs"
        assert row["sex"] == "female"
    assert Counter(r["condition"] for r in samplesheet) == {"ambientpH": 15, "lowpH": 15}
    assert len({r["sample_accession"] for r in samplesheet}) == 30


def test_only_m_t_193_disagrees_with_its_alias(samplesheet, study):
    """Aliases code C/T; one T sample is ambient by title and tissue."""
    alias_ph = {"C": "ambientpH", "T": "lowpH"}
    mismatched = [r["sample_alias"] for r in samplesheet
                  if alias_ph[r["sample_alias"].split("-")[1]] != r["condition"]]
    assert mismatched == ["M-T-193"]
    assert "M-T-193" in study["limitations"]


def test_one_primary_exposure_comparison(study):
    (comp,) = study["comparisons"]
    assert comp["comparison_id"] == COMPARISON
    assert comp["meta_analysis_primary"] is True
    assert comp["tissue"] == "eggs" and comp["life_stage"] == "gamete"
    assert comp["stressor_standardized"] == "ocean_acidification"
    assert comp["contrast_type"] == "exposure_response"
    assert comp["resilience_classification"] == "exposure_only"
    assert comp["phenotype_direction"] == "not_applicable"
    assert comp["treatment_condition"].startswith("Eggs from 15 females primed at low pH")
    assert comp["sample_size"] == 30 and comp["biological_replicates"] == 15
    assert comp["results_file"] is None


def test_unpublished_design_caveats_are_recorded(study):
    assert "ambiguous_phenotype_definition" in study["quality_flags"]
    limitations = " ".join(study["limitations"].split())
    for text in ("No publication", "Tank structure is unknown", "maternal provisioning"):
        assert text in limitations
    assert "LABEL CHECK" in study["provenance"]["curation_notes"]


def test_config_runs_the_full_length_paired_path():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*single_end\s*=\s*false\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'ambientpH'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'lowpH'", text, re.M)
    assert "GCF_026571515.1" in text
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
