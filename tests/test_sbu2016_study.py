"""Curation tests for SBU2016_OA_MANTLE.

The sixth real hard clam (Mercenaria mercenaria) study and the third hard
clam acidification study: an unpublished Stony Brook deposit of mantle from
22-month-old clams held at elevated ('Oa clam', E) or control ('control
clam', A) pCO2, 2 groups x 3 clams per arm, sampled 2016-06. These tests pin
the design taken from the submitted file names (one run is filed under the
wrong BioSample), the prespecified comparison, the exposure-only
classification, the NCBI download provenance, that the committed run is the
registered one (full-length path, 6 vs 6, reference as fetched), and the
recorded caveats: library composition differs between arms and the response
does not replicate the lab's other acidification studies.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "SBU2016_OA_MANTLE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
COMPARISON = "oa_vs_ambient_22mo_mantle"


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


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_comes_from_submitted_file_names(samplesheet, ena_provenance):
    assert ena_provenance["bioproject"] == "PRJNA909768"
    assert len(samplesheet) == ena_provenance["n_runs"] == 12
    assert ena_provenance["n_samples"] == 11  # A2b's run sits on A2a's BioSample
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    for row in samplesheet:
        m = re.fullmatch(r"C22mo(A|E)([12])([abc])", row["sample_id"])
        assert m, row["sample_id"]
        assert row["condition"] == row["treatment"] == m.group(1)
        assert row["group"] == m.group(2)
        assert row["tissue"] == "mantle"
    assert Counter(r["condition"] for r in samplesheet) == {"A": 6, "E": 6}
    assert Counter((r["condition"], r["group"]) for r in samplesheet) == dict.fromkeys(
        [("A", "1"), ("A", "2"), ("E", "1"), ("E", "2")], 3
    )
    assert len({r["sample_id"] for r in samplesheet}) == 12


def test_misfiled_run_is_keyed_as_a2b(samplesheet):
    rows = {r["run_accession"]: r for r in samplesheet}
    assert rows["SRR22561756"]["sample_id"] == "C22moA2b"
    assert rows["SRR22561756"]["sample_alias"] == "C22moA2a"
    assert rows["SRR22561757"]["sample_id"] == "C22moA2a"
    assert rows["SRR22561756"]["sample_accession"] == rows["SRR22561757"]["sample_accession"]


def test_comparison_is_exposure_only_and_primary(study):
    (comp,) = study["comparisons"]
    assert comp["comparison_id"] == COMPARISON
    assert comp["meta_analysis_primary"] is True
    assert comp["tissue"] == "mantle"
    assert comp["resilience_classification"] == "exposure_only"
    assert comp["contrast_type"] == "exposure_response"
    assert comp["phenotype"] == "acidification_tolerance"
    assert comp["stressor_standardized"] == "ocean_acidification"
    assert comp["sample_size"] == 12 and comp["biological_replicates"] == 6
    assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


def test_the_committed_run_is_the_one_registered():
    """Full-length path, no covariates, 6 vs 6, reference as fetched."""
    path = STUDY_DIR / f"{STUDY_ID}_{COMPARISON}_workflow_manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["control_levels"] == ["A"]
    assert manifest["parameters"]["treatment_levels"] == ["E"]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 12
    assert manifest["deseq2_design"]["residual_df"] == 10
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """All 12 runs (24 files) came from NCBI fastq-dump; each has a SHA-256."""
    rows = _tsv("fastq_ncbi_provenance.tsv")
    runs = {r["run_accession"] for r in samplesheet}
    assert len(rows) == 24
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (run, mate) for run in runs for mate in ("1", "2")
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {"A", "E"}
    assert all(r["passes"] == "True" for r in rows)


def test_library_composition_qc_records_the_arm_difference(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        assert float(row["salmon_percent_mapped"]) + float(row["percent_mitochondrial_R1_100k"]) <= 100
    mito = {arm: sorted(float(r["percent_mitochondrial_R1_100k"]) for r in rows if r["condition"] == arm)
            for arm in ("A", "E")}
    # Control libraries are more mitochondrial than OA libraries.
    assert sum(mito["A"]) / 6 > sum(mito["E"]) / 6 + 10


def test_caveats_are_recorded(study):
    assert {"raw_data_available", "single_timepoint", "ambiguous_phenotype_definition"} <= set(
        study["quality_flags"]
    )
    limitations = " ".join(study["limitations"].split())
    assert "Group structure unknown" in limitations
    assert "One mislabelled run" in limitations
    assert "Library composition differs between arms" in limitations
    assert "No agreement with the lab's other acidification studies" in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_runs_the_full_length_path():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert not re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'A'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'E'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
