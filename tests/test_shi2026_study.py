"""Curation tests for SHI2026_HEAT_POPULATIONS.

The first Manila clam (Ruditapes philippinarum) population contrast with a
measured tolerance difference: gills of a southern (Lianjiang, more heat
tolerant) and a northern (Laizhou) population, both after 24 h at 33 C, each
library the pooled gills of 5 clams from one tank, 3 tanks per population
(Shi et al. 2026, BMC Genomics). These tests pin the deposited design, the
single prespecified comparison with the tolerant population as the treatment
arm, the NCBI download provenance for paired-end files, that the committed
run is the registered one (paired-end full-length path, 3 vs 3, reference as
fetched), and the recorded caveats: one population per arm, the Southern_3
outlier, presence/absence genes and the paper/deposit discrepancies.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "SHI2026_HEAT_POPULATIONS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
COMPARISON = "southern_vs_northern_33c_gill"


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


def test_design_is_six_tank_pools(samplesheet):
    provenance = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert provenance["bioproject"] == "PRJNA1190343"
    assert len(samplesheet) == provenance["n_runs"] == 6
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    place = {"Southern": "Lianjiang", "Northern": "LaiZhou"}
    for row in samplesheet:
        m = re.fullmatch(r"(Southern|Northern)_([123])", row["sample_id"])
        assert m, row["sample_id"]
        assert row["condition"] == m.group(1)
        assert place[m.group(1)].lower() in row["geo_loc_name"].lower()
    assert Counter(r["condition"] for r in samplesheet) == {"Southern": 3, "Northern": 3}
    assert len({r["sample_accession"] for r in samplesheet}) == 6


def test_one_primary_comparison_with_the_tolerant_population_as_treatment(study):
    (comp,) = study["comparisons"]
    assert comp["comparison_id"] == COMPARISON
    assert comp["meta_analysis_primary"] is True
    assert comp["tissue"] == "gill"
    assert comp["stressor_standardized"] == "temperature"
    assert comp["phenotype"] == "thermal_tolerance"
    assert comp["phenotype_direction"] == "increase"
    assert comp["resilience_classification"] == "resilience"
    assert comp["contrast_type"] == "phenotype_difference_under_exposure"
    assert comp["treatment_condition"].startswith("Southern")
    assert comp["sample_size"] == 6 and comp["biological_replicates"] == 3
    assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


def test_the_committed_run_is_the_one_registered():
    """Paired-end full-length path, no covariates, 3 vs 3, reference as fetched."""
    path = STUDY_DIR / f"{STUDY_ID}_{COMPARISON}_workflow_manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["single_end"] is False
    assert manifest["parameters"]["control_levels"] == ["Northern"]
    assert manifest["parameters"]["treatment_levels"] == ["Southern"]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 6
    assert manifest["deseq2_design"]["residual_df"] == 4
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """All 6 paired-end runs came from NCBI fastq-dump, both mates recorded."""
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert len(rows) == 12
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], mate) for r in samplesheet for mate in ("1", "2")
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = {r["condition"]: r for r in _tsv("replicate_dispersion_qc.tsv")}
    assert set(rows) == {"Northern", "Southern"}
    assert all(r["passes"] == "True" for r in rows.values())
    # The Southern_3 outlier raises the southern dispersion above the northern.
    assert float(rows["Southern"]["median_dispersion"]) > float(rows["Northern"]["median_dispersion"])


def test_library_composition_confirms_manila_clam(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        assert float(row["salmon_percent_mapped"]) > 60
        assert float(row["salmon_percent_mapped"]) + float(row["percent_mitochondrial_200k"]) <= 100
        assert int(row["philippinarum_specific_mt_kmers"]) > 100 * int(row["variegatus_specific_mt_kmers"]) + 1000


def test_caveats_are_recorded(study):
    assert {"low_replication", "single_timepoint"} <= set(study["quality_flags"])
    limitations = " ".join(study["limitations"].split())
    for text in ("One population per arm", "No unheated libraries", "Pooled libraries",
                 "Southern_3", "presence/absence", "1,022"):
        assert text in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_runs_the_paired_end_full_length_path():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert not re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'Northern'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'Southern'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
