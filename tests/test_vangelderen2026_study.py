"""Curation tests for VANGELDEREN2026_HYPOXIA_GANGLIA.

The first mussel hypoxia study and the first bivalve nervous-tissue study:
Mediterranean mussel (Mytilus galloprovincialis) pedal ganglia after
normoxia, hypoxia, or hypoxia then reoxygenation, 3 mussels per condition,
single-end RNA-seq (van Gelderen et al. 2026, Research Square preprint).
These tests pin the deposited design (RNA-seq runs only), the two
prespecified comparisons against shared normoxia controls (only hypoxia is
primary), the exposure-only classification, the NCBI download provenance for
single-end files, that the committed runs are the registered ones
(single-end full-length path, 3 vs 3, reference as fetched), and the
recorded caveats: isolate (batch) structure, a reoxygenation response that
largely repeats the hypoxia one, and an unconfirmed species.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "VANGELDEREN2026_HYPOXIA_GANGLIA"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
PRIMARY = "hypoxia_vs_normoxia_pedal_ganglia"
SECONDARY = "reoxygenation_vs_normoxia_pedal_ganglia"
TREATMENT = {PRIMARY: "Hypoxia", SECONDARY: "Reoxygenation"}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_the_nine_rnaseq_runs(samplesheet):
    provenance = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert provenance["bioproject"] == "PRJNA1417745"
    assert len(samplesheet) == provenance["n_runs"] == 9
    header = list(samplesheet[0].keys())
    assert header.count("condition") == 1  # the duplicate column was dropped
    assert {r["library_layout"] for r in samplesheet} == {"SINGLE"}
    letter = {"N": "Normoxia", "H": "Hypoxia", "R": "Reoxygenation"}
    for row in samplesheet:
        m = re.fullmatch(r"([NHR])([123])", row["sample_id"])
        assert m, row["sample_id"]
        assert row["condition"] == letter[m.group(1)]
        assert row["isolate"] == m.group(2)
    assert Counter(r["condition"] for r in samplesheet) == dict.fromkeys(letter.values(), 3)
    assert len({r["sample_accession"] for r in samplesheet}) == 9


def test_two_comparisons_share_controls_and_only_hypoxia_is_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {PRIMARY, SECONDARY}
    assert comps[PRIMARY]["meta_analysis_primary"] is True
    assert comps[SECONDARY]["meta_analysis_primary"] is False
    for comp in comps.values():
        assert comp["tissue"] == "nerve_ganglia"
        assert comp["stressor_standardized"] == "hypoxia"
        assert comp["phenotype"] == "hypoxia_tolerance"
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["sample_size"] == 6 and comp["biological_replicates"] == 3
        assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison", [PRIMARY, SECONDARY])
def test_the_committed_run_is_the_one_registered(comparison):
    """Single-end full-length path, no covariates, 3 vs 3, reference as fetched."""
    path = STUDY_DIR / f"{STUDY_ID}_{comparison}_workflow_manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["single_end"] is True
    assert manifest["parameters"]["control_levels"] == ["Normoxia"]
    assert manifest["parameters"]["treatment_levels"] == [TREATMENT[comparison]]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 6
    assert manifest["deseq2_design"]["residual_df"] == 4
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """All 9 single-end runs came from NCBI fastq-dump, recorded as mate 0."""
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert len(rows) == 9
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], "0") for r in samplesheet
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {"Normoxia", "Hypoxia", "Reoxygenation"}
    assert all(r["passes"] == "True" for r in rows)


def test_library_composition_qc_covers_every_run(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        assert float(row["salmon_percent_mapped"]) + float(row["percent_mitochondrial_200k"]) <= 100
    # Isolate 3 libraries are the most mitochondrial in every condition.
    mito = {r["sample_id"]: float(r["percent_mitochondrial_200k"]) for r in rows}
    for c in "NHR":
        assert mito[f"{c}3"] > max(mito[f"{c}1"], mito[f"{c}2"])


def test_caveats_are_recorded(study):
    assert {"low_replication", "species_assignment_unverified", "ambiguous_phenotype_definition"} <= set(
        study["quality_flags"]
    )
    limitations = " ".join(study["limitations"].split())
    for text in ("Exposure only", "Batch.", "Reoxygenation is not independent of hypoxia",
                 "Species not confirmed", "Preprint"):
        assert text in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_runs_the_single_end_full_length_path():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'Normoxia'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'Hypoxia'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
