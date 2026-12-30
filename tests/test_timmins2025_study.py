"""Curation tests for TIMMINS2025_OA_PARENTAL.

Manila clam parental OA priming: eggs from 15 low-pH-primed and 15
ambient-pH females, one library each (PRJNA1289209, no publication yet).
These tests pin the species (the deposit is Ruditapes philippinarum, not the
template's oyster), the design read from the sample titles, the one sample
whose alias disagrees with its title, the single prespecified comparison
and its direction, and the caveats that keep the unpublished design visible,
then that the committed run is the registered one (paired-end full-length
path, 15 vs 15), the NCBI download provenance, the replicate and composition
QC, and the recorded caveats on the weak egg signal.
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
    assert comp["results_file"] == (
        f"data/studies/{STUDY_ID}/{STUDY_ID}_{COMPARISON}_dge_standardized.tsv"
    )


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


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def test_the_comparison_is_harmonized_from_a_committed_run(study):
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"
    (comp,) = study["comparisons"]
    assert (REPO_ROOT / comp["results_file"]).exists()
    rows = _tsv(f"{STUDY_ID}_{COMPARISON}_dge_standardized.tsv")
    tested = [r for r in rows if r["padj"] not in ("", "NA")]
    hits = [r for r in tested if float(r["padj"]) < 0.05]
    assert len(tested) == 24693
    assert len(hits) == 102
    assert sum(float(r["log2FoldChange"]) > 0 for r in hits) == 36


def test_the_committed_run_is_the_one_registered():
    """Paired-end full-length path, no covariates, 15 vs 15, reference as fetched."""
    manifest = json.loads(
        (STUDY_DIR / f"{STUDY_ID}_{COMPARISON}_workflow_manifest.json").read_text()
    )
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["single_end"] is False
    assert manifest["parameters"]["control_levels"] == ["ambientpH"]
    assert manifest["parameters"]["treatment_levels"] == ["lowpH"]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 30
    assert manifest["deseq2_design"]["residual_df"] == 28
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """All 30 paired-end runs came from NCBI fastq-dump, both mates recorded."""
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert len(rows) == 60
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], mate) for r in samplesheet for mate in ("1", "2")
    }
    expected = {r["run_accession"]: r["read_count"] for r in samplesheet}
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"] == expected[row["run_accession"]]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = {r["condition"]: r for r in _tsv("replicate_dispersion_qc.tsv")}
    assert set(rows) == {"ambientpH", "lowpH"}
    assert all(r["passes"] == "True" and r["n_samples"] == "15" for r in rows.values())
    assert all(float(r["median_dispersion"]) > 0.05 for r in rows.values())


def test_library_composition_confirms_manila_clam_eggs(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        mapped, mt = float(row["salmon_percent_mapped"]), float(row["percent_mitochondrial_200k"])
        # Eggs are mitochondria-rich, so nuclear mapping is low (limitation 7).
        assert 30 < mapped < 50 and 25 < mt < 50
        assert mapped + mt <= 100
        assert int(row["philippinarum_specific_mt_kmers"]) > 50 * int(row["variegatus_specific_mt_kmers"])


def test_weak_signal_and_label_sensitivity_are_recorded(study):
    limitations = " ".join(study["limitations"].split())
    assert "egg response is weak" in limitations and "leave-one-out" in limitations
    assert "mitochondria-rich" in limitations
    header = STUDY_PATH.read_text().split("study_id:")[0]
    assert "M-T-193 (limitation 3) is not resolved by the data" in header
    notes = study["provenance"]["curation_notes"]
    for tag in ("DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes
