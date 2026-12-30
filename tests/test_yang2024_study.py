"""Curation tests for YANG2024_HETEROSIS_LARVAE.

Pacific oyster hybrid vigour: eyed pediveligers of one orange-shell x
'Haida No. 1' hybrid family (OH) against its two parental-line families
(OO, HH), three incubators each (PRJNA900427; Yang & Li 2024). These tests
pin the design (one family per cross, 3 libraries each), the two
prespecified comparisons and the primary, the no-stressor mapping, then
that the committed runs are the registered ones, the NCBI download
provenance, the replicate, composition and leave-one-out QC, and the
recorded finding that the hybrid shows line inheritance, not heterosis.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "YANG2024_HETEROSIS_LARVAE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
PRIMARY = "hybrid_vs_orange_line_larvae"
SECONDARY = "hybrid_vs_haida_line_larvae"
CONTROLS = {PRIMARY: "OO", SECONDARY: "HH"}
# (tested genes, padj < 0.05, of which higher in the hybrid)
EXPECTED_DE = {PRIMARY: (24163, 108, 92), SECONDARY: (26283, 25, 22)}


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


def test_species_and_reference(study):
    assert study["species"] == "Magallana gigas"
    assert study["genome_assembly"] == "GCF_963853765.1"
    assert study["accessions"]["bioproject"] == "PRJNA900427"
    assert study["accessions"]["doi"] == "10.1007/s11802-024-5643-8"


def test_design_is_three_families_of_three_incubators(samplesheet):
    assert len(samplesheet) == 9
    assert Counter(r["condition"] for r in samplesheet) == {"OO": 3, "OH": 3, "HH": 3}
    for row in samplesheet:
        assert re.fullmatch(r"(OO|OH|HH)[123]", row["sample_id"])
        assert row["condition"] == row["cross"] == row["sample_id"][:2]
    assert len({r["run_accession"] for r in samplesheet}) == 9
    assert len({r["sample_accession"] for r in samplesheet}) == 9


def test_two_prespecified_comparisons_with_the_hybrid_as_treatment(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {PRIMARY, SECONDARY}
    assert comps[PRIMARY]["meta_analysis_primary"] is True
    assert comps[SECONDARY]["meta_analysis_primary"] is False
    for cid, comp in comps.items():
        assert comp["stressor_standardized"] == "no_applied_stressor"
        assert comp["phenotype"] == "larval_viability"
        assert comp["phenotype_direction"] == "increase"
        assert comp["contrast_type"] == "baseline_phenotype_difference"
        assert comp["resilience_classification"] == "resilience"
        assert comp["tissue"] == "whole_larva" and comp["life_stage"] == "larva"
        assert comp["sample_size"] == 6 and comp["biological_replicates"] == 3
        assert comp["treatment_condition"].startswith("OH:")
        assert comp["control_condition"].startswith(f"{CONTROLS[cid]}:")
        assert comp["results_file"] == (
            f"data/studies/{STUDY_ID}/{STUDY_ID}_{cid}_dge_standardized.tsv"
        )
        assert (REPO_ROOT / comp["results_file"]).exists()


def test_family_level_replication_is_flagged(study):
    for flag in ("family_level_replication", "low_replication", "single_timepoint"):
        assert flag in study["quality_flags"]
    limitations = " ".join(study["limitations"].split())
    assert "One family per cross" in limitations
    assert "HH vs OO is not registered" in STUDY_PATH.read_text()


def test_config_runs_the_paired_full_length_path():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert "GCF_963853765.1" in text


@pytest.mark.parametrize("cid", [PRIMARY, SECONDARY])
def test_committed_run_is_the_one_registered(cid):
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").read_text())
    params = manifest["parameters"]
    assert params["tag_seq"] is False and params["single_end"] is False
    assert params["control_levels"] == [CONTROLS[cid]]
    assert params["treatment_levels"] == ["OH"]
    design = manifest["deseq2_design"]
    assert design["design"] == "~condition"
    assert design["n_libraries_or_units"] == 6 and design["residual_df"] == 4
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


@pytest.mark.parametrize("cid", [PRIMARY, SECONDARY])
def test_de_counts_match_the_record(cid):
    rows = _tsv(f"{STUDY_ID}_{cid}_dge_standardized.tsv")
    tested = [r for r in rows if r["padj"] not in ("", "NA")]
    hits = [r for r in tested if float(r["padj"]) < 0.05]
    n_tested, n_hits, n_up = EXPECTED_DE[cid]
    assert len(tested) == n_tested
    assert len(hits) == n_hits
    assert sum(float(r["log2FoldChange"]) > 0 for r in hits) == n_up


def test_no_gene_is_significant_in_both_comparisons():
    """The heterosis pattern (OH differs from both parents) is absent."""
    sig = {}
    for cid in (PRIMARY, SECONDARY):
        rows = _tsv(f"{STUDY_ID}_{cid}_dge_standardized.tsv")
        sig[cid] = {r["gene_id"] for r in rows if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05}
    assert sig[PRIMARY] and sig[SECONDARY]
    assert not sig[PRIMARY] & sig[SECONDARY]


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert len(rows) == 18
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], mate) for r in samplesheet for mate in ("1", "2")
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = {r["condition"]: r for r in _tsv("replicate_dispersion_qc.tsv")}
    assert set(rows) == {"OO", "OH", "HH"}
    for row in rows.values():
        assert row["passes"] == "True" and row["n_samples"] == "3"
        assert 0.02 < float(row["median_dispersion"]) < 0.04


def test_library_composition_confirms_c_gigas(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        assert row["mt_type"] == "gigas"
        assert int(row["gigas_specific_mt_kmers"]) > 20 * int(row["angulata_specific_mt_kmers"])
        assert 80 < float(row["salmon_percent_mapped"]) < 86
        assert float(row["percent_rrna_of_mapped"]) < 8


def test_leave_one_out_keeps_every_sign():
    rows = _tsv("leave_one_out_qc.tsv")
    assert Counter(r["comparison_id"] for r in rows) == {PRIMARY: 6, SECONDARY: 6}
    for row in rows:
        assert row["same_sign"] == row["n_full"]
        assert int(row["retained_of_full"]) >= 0.4 * int(row["n_full"])
    assert {int(r["n_full"]) for r in rows if r["comparison_id"] == PRIMARY} == {108}


def test_line_inheritance_finding_and_provenance_are_recorded(study):
    header = STUDY_PATH.read_text().split("study_id:")[0]
    for text in ("NO HETEROSIS SIGNATURE", "LEAVE-ONE-OUT", "LIBRARY STRUCTURE"):
        assert text in header
    assert study["qc_status"] == "passed_with_warnings"
    assert study["analysis_status"] == "harmonized"
    limitations = " ".join(study["limitations"].split())
    assert "inherited from its Haida sire" in limitations
    assert "no heterosis signature" in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes
