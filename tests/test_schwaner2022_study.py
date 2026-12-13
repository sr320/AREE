"""Curation tests for SCHWANER2022_OA_FLUIDS.

The fourth real hard clam (Mercenaria mercenaria) study and the first hard
clam acidification study: adult clams held one year in acidified (pH ~7.27)
or ambient (pH ~8.01) flow-through seawater, 8 clams per arm, with cells from
hemolymph and from extrapallial fluid (EPF) of each clam sequenced
separately. These tests pin the fluid x treatment design taken from the
sample aliases, the prespecified primary comparison (hemolymph), the
exposure-only classification, the NCBI download provenance, the recorded
cross-fluid clam pairing, and that both committed runs are the registered
ones (full-length path, 8 vs 8 clams, reference as fetched).
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "SCHWANER2022_OA_FLUIDS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
PRIMARY = "oa_vs_ambient_hemolymph_1yr"
SECONDARY = "oa_vs_ambient_epf_1yr"
LEVELS = {PRIMARY: ("Hemo_Control", "Hemo_OA"), SECONDARY: ("EPF_Control", "EPF_OA")}
TISSUES = {PRIMARY: "hemocytes", SECONDARY: "extrapallial_fluid_cells"}
GROUPS = ("Hemo_Control", "Hemo_OA", "EPF_Control", "EPF_OA")
BIOSAMPLE_TISSUE = {"Hemo": "Hemolymph", "EPF": "Extrapallial fluid"}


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


def test_conditions_come_from_aliases_and_agree_with_biosample_tissue(samplesheet, ena_provenance):
    assert ena_provenance["bioproject"] == "PRJNA900255"
    assert len(samplesheet) == ena_provenance["n_runs"] == ena_provenance["n_samples"] == 32
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    for row in samplesheet:
        m = re.fullmatch(r"(EPF|Hemo)_(Control|OA)_([1-8])", row["sample_alias"])
        assert m, row["sample_alias"]
        assert row["sample_id"] == row["sample_alias"]
        assert row["fluid"] == m.group(1) and row["treatment"] == m.group(2)
        assert row["condition"] == f"{m.group(1)}_{m.group(2)}"
        assert row["tissue"] == BIOSAMPLE_TISSUE[m.group(1)]


def test_eight_libraries_per_fluid_and_treatment(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == dict.fromkeys(GROUPS, 8)
    assert len({r["sample_accession"] for r in samplesheet}) == 32
    assert len({r["isolate"] for r in samplesheet}) == 32


def test_hemolymph_is_primary_and_both_are_exposure_only(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {PRIMARY, SECONDARY}
    assert comps[PRIMARY]["meta_analysis_primary"] is True
    assert not comps[SECONDARY].get("meta_analysis_primary", False)
    for cid, comp in comps.items():
        assert comp["tissue"] == TISSUES[cid]
        assert comp["life_stage"] == "adult"
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["phenotype"] == "acidification_tolerance"
        assert comp["stressor_standardized"] == "ocean_acidification"
        assert comp["exposure_duration"] == "one year"
        assert comp["sample_size"] == 16 and comp["biological_replicates"] == 8


def test_both_comparisons_have_results(study):
    for comp in study["comparisons"]:
        assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison_id", [PRIMARY, SECONDARY])
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    """Full-length path, no covariates, one fluid, 8 vs 8 clams, reference as fetched."""
    manifest = _manifest(comparison_id)
    control, treatment = LEVELS[comparison_id]
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["control_levels"] == [control]
    assert manifest["parameters"]["treatment_levels"] == [treatment]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 16
    assert manifest["deseq2_design"]["residual_df"] == 14
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """All 32 runs (64 files) came from NCBI fastq-dump; each has a SHA-256."""
    with open(STUDY_DIR / "fastq_ncbi_provenance.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    runs = {r["run_accession"] for r in samplesheet}
    assert len(runs) == 32
    assert len(rows) == 64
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
    assert {r["condition"] for r in rows} == set(GROUPS)
    assert all(r["passes"] == "True" for r in rows)


def test_shared_clams_and_caveats_are_recorded(study):
    for comp in study["comparisons"]:
        assert comp["exposure_timing"] is None
    assert {"tank_level_replication", "ambiguous_phenotype_definition"} <= set(
        study["quality_flags"]
    )
    limitations = " ".join(study["limitations"].split())
    assert "alias number is the clam" in limitations
    assert "not independent" in limitations
    assert "Weak separation" in limitations
    assert "PAIRING CHECK" in study["provenance"]["curation_notes"]


def test_config_runs_the_full_length_path_with_hemolymph_as_default():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert not re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'Hemo_Control'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'Hemo_OA'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
