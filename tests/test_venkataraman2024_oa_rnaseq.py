"""Curation tests for VENKATARAMAN2024_OA_RNASEQ.

Total RNA-seq of the same 26 C. virginica oysters as VENKATARAMAN2024_OA_WGBS
(PRJNA1089235; Venkataraman et al. 2024). These tests pin the design parsed
from ENA, the one-to-one pairing with the WGBS animals that lets the two
assays be linked, the shared comparison ids, the exposure_only
classification, and the rRNA exclusion list.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "VENKATARAMAN2024_OA_RNASEQ"
WGBS_ID = "VENKATARAMAN2024_OA_WGBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN_DIR = STUDY_DIR / "run"
RRNA = STUDY_DIR / "GCF_053477285.1-RS_2025_12_rRNA.txt"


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


def test_design_from_ena(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA1089235"
    assert len(samplesheet) == 26
    assert Counter(r["condition"] for r in samplesheet) == {
        "female_control": 8, "female_exposed": 8, "male_control": 4, "male_exposed": 6}
    manifest = _rows(STUDY_DIR / "fastq_manifest.tsv")
    assert len(manifest) == 52
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}


def test_pairs_one_to_one_with_wgbs_animals(samplesheet):
    """S<id> here is animal <id> in the WGBS study, in the same group."""
    wgbs = {r["sample_alias"]: r["condition"]
            for r in _rows(DATA_DIR / "studies" / WGBS_ID / "samplesheet.tsv")}
    pairs = {re.sub(r"^S", "", r["sample_alias"]): r["condition"] for r in samplesheet}
    assert pairs == wgbs
    # The two assays never share a run.
    wgbs_runs = {r["run_accession"] for r in _rows(DATA_DIR / "studies" / WGBS_ID / "samplesheet.tsv")}
    assert not wgbs_runs & {r["run_accession"] for r in samplesheet}


def test_comparisons_match_wgbs_and_run_files(study):
    wgbs = yaml.safe_load((STUDIES_DIR / f"{WGBS_ID}.yaml").read_text())
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {c["comparison_id"] for c in wgbs["comparisons"]}
    assert comps["female_gonad_elevated_vs_control"].get("meta_analysis_primary") is True
    for c in comps.values():
        assert c["resilience_classification"] == "exposure_only"
        assert c["contrast_type"] == "exposure_response"
        assert c["stressor_standardized"] == "ocean_acidification"
    run = {r["comparison_id"]: (r["control_level"], r["treatment_level"])
           for r in _rows(RUN_DIR / "comparisons.tsv")}
    assert run == {
        "female_gonad_elevated_vs_control": ("female_control", "female_exposed"),
        "male_sperm_elevated_vs_control": ("male_control", "male_exposed"),
    }
    assert study["genome_assembly"] == wgbs["genome_assembly"] == "GCF_053477285.1"


def test_rrna_exclusion_list():
    lines = RRNA.read_text().splitlines()
    ids = [ln.split("#")[0].strip() for ln in lines if ln.split("#")[0].strip()]
    assert len(ids) == len(set(ids)) == 176
    assert all(i.isdigit() for i in ids)  # NCBI GeneIDs, as in tx2gene.tsv
    assert any("176 of 176 are in tx2gene.tsv" in ln for ln in lines)


# ---------------------------------------------------------------------------
# Results of the Klone run (2026-12-05) and the QC applied before harmonizing.
# ---------------------------------------------------------------------------
LEVELS = {
    "female_gonad_elevated_vs_control": (["female_control"], ["female_exposed"], 16),
    "male_sperm_elevated_vs_control": (["male_control"], ["male_exposed"], 10),
}
# comparison: (genes tested, padj < 0.05, of which up at elevated pCO2)
DGE_EXPECTED = {
    "female_gonad_elevated_vs_control": (24293, 36, 15),
    "male_sperm_elevated_vs_control": (29365, 21, 14),
}


def _manifest(comparison_id):
    return json.loads((STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json").read_text())


def test_qc_status_and_results_files(study):
    assert study["qc_status"] == "passed_with_warnings"
    assert study["analysis_status"] == "harmonized"
    for c in study["comparisons"]:
        expected = f"data/studies/{STUDY_ID}/{STUDY_ID}_{c['comparison_id']}_dge_standardized.tsv"
        assert c["results_file"] == expected
        assert (STUDY_DIR.parent.parent.parent / expected).exists()
    # The divergence from the paper and the male presence/absence pattern are surfaced.
    assert "presence/absence" in study["limitations"]
    assert "where the paper found none" in study["limitations"]
    assert "no library excluded" in study["provenance"]["curation_notes"]


@pytest.mark.parametrize("comparison_id", sorted(DGE_EXPECTED))
def test_dge_counts(comparison_id):
    rows = _rows(STUDY_DIR / f"{STUDY_ID}_{comparison_id}_dge_standardized.tsv")
    tested = [r for r in rows if r["padj"] not in ("", "NA", "nan")]
    sig = [r for r in tested if float(r["padj"]) < 0.05]
    up = sum(float(r["log2FoldChange"]) > 0 for r in sig)
    assert (len(tested), len(sig), up) == DGE_EXPECTED[comparison_id]


def test_male_presence_absence_gene():
    """LOC144624682: zero in every control male, expressed in every exposed male."""
    rows = {r["gene_id"]: r for r in _rows(
        STUDY_DIR / f"{STUDY_ID}_male_sperm_elevated_vs_control_dge_standardized.tsv")}
    r = rows["144624682"]
    assert float(r["log2FoldChange"]) > 10 and float(r["padj"]) < 1e-15


@pytest.mark.parametrize("comparison_id", sorted(LEVELS))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    manifest = _manifest(comparison_id)
    control, treatment, n = LEVELS[comparison_id]
    params = manifest["parameters"]
    assert params["single_end"] is False and params["tag_seq"] is False
    assert params["control_levels"] == control
    assert params["treatment_levels"] == treatment
    assert not params.get("exclude_samples")
    design = manifest["deseq2_design"]
    assert design["design"] == "~condition"
    assert design["n_libraries_or_units"] == n
    assert design["residual_df"] == n - 2
    excl = design["exclude_genes"]
    assert excl["n_listed"] == 176 and excl["n_excluded"] == 15
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_dispersion_passes_in_every_group():
    rows = _rows(STUDY_DIR / "replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {
        "female_control", "female_exposed", "male_control", "male_exposed"}
    assert all(r["passes"] == "True" and float(r["median_dispersion"]) > 0.05 for r in rows)


def test_library_qc_tables_cover_every_library_without_exclusion(samplesheet):
    rrna = _rows(STUDY_DIR / "rrna_fraction_qc.tsv")
    assert {r["run_accession"] for r in rrna} == {r["run_accession"] for r in samplesheet}
    assert all(r["excluded"] == "False" for r in rrna)
    by_id = {r["sample_id"]: r for r in rrna}
    females = [r for r in rrna if r["condition"].startswith("female")]
    males = [r for r in rrna if r["condition"].startswith("male")]
    assert all(45 < float(r["percent_mapped"]) < 65 for r in females)
    assert all(15 < float(r["percent_mapped"]) < 40 for r in males)
    # S64M is the one rRNA-heavy library; every other is under 3%.
    assert float(by_id["S64M"]["percent_rrna_of_quantified"]) > 40
    assert all(float(r["percent_rrna_of_quantified"]) < 3 for r in rrna if r["sample_id"] != "S64M")
    pca = _rows(STUDY_DIR / "library_quality_pca.tsv")
    assert {r["sample_id"] for r in pca} == set(by_id)
