"""Curation tests for DONG2023_HEAT_HARDENING.

Thick-shell mussel (Mytilus coruscus) gill, 3 heat-hardened vs 3 wild adults,
paired-end BGISEQ-500 RNA-seq (Dong et al. 2023, Sci Total Environ). The first
study run against a GenBank-route reference bundle (MCOR1.1). These tests pin
the deposited design, the single prespecified comparison, the NCBI download
provenance, that the committed run is the fixed rerun (transcript ids kept
whole, so genes are not merged by scaffold), that every gene resolves through
the M. coruscus crosswalk, and the curation findings: one mussel per library,
all six M. coruscus by mitochondrial k-mers.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "DONG2023_HEAT_HARDENING"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
CID = "heat_hardened_vs_wild_gill"
CROSSWALK = DATA_DIR / "reference" / "crosswalk" / "mcoru_gene_id_crosswalk.tsv"


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def manifest():
    return json.loads((STUDY_DIR / f"{STUDY_ID}_{CID}_workflow_manifest.json").read_text())


def _tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_six_mussels_in_two_arms(samplesheet):
    provenance = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert provenance["bioproject"] == "PRJNA955399"
    assert len(samplesheet) == provenance["n_runs"] == provenance["n_samples"] == 6
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    assert Counter(r["condition"] for r in samplesheet) == {"H": 3, "W": 3}
    for row in samplesheet:
        assert row["sample_id"][0] == row["condition"]
        assert ("heat-harden" in row["isolate"]) is (row["condition"] == "H")
        assert row["tissue"] == "Gill"


def test_one_prespecified_comparison(study):
    assert study["species"] == "Mytilus coruscus"
    assert study["genome_assembly"] == "MCOR1.1"
    (comp,) = study["comparisons"]
    assert comp["comparison_id"] == CID
    assert comp["meta_analysis_primary"] is True
    assert comp["stressor_standardized"] == "temperature"
    assert comp["phenotype"] == "thermal_tolerance"
    assert comp["phenotype_direction"] == "increase"
    assert comp["resilience_classification"] == "resilience"
    assert comp["contrast_type"] == "exposure_response"
    assert comp["sample_size"] == 6 and comp["biological_replicates"] == 3
    assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


def test_the_committed_run_is_the_fixed_rerun(manifest):
    """Paired-end full-length path, W vs H, transcript ids kept whole (#172)."""
    params = manifest["parameters"]
    assert params["single_end"] is False and params["tag_seq"] is False
    assert params["control_levels"] == ["W"] and params["treatment_levels"] == ["H"]
    design = manifest["deseq2_design"]
    assert design["design"] == "~condition"
    assert design["n_libraries_or_units"] == 6 and design["residual_df"] == 4
    assert design["transcript_version_stripped"] is False
    assert manifest["warnings"] == []
    ref = manifest["reference"]
    assert ref["genome_assembly"] == "GCA_011752425.2"
    assert all(f.get("matches_bundle_provenance", True) for f in ref["files"])


def test_genes_are_locus_tags_and_not_merged_by_scaffold():
    rows = _tsv(STUDY_DIR / f"{STUDY_ID}_{CID}_dge_standardized.tsv")
    ids = [r["gene_id"] for r in rows]
    assert len(ids) == len(set(ids)) == 28793   # the merged first run had 4,507
    assert all(re.fullmatch(r"MCOR_\d+", g) for g in ids)
    sig = [r for r in rows if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05]
    assert len(sig) == 529
    assert sum(float(r["log2FoldChange"]) > 0 for r in sig) == 277


def test_every_gene_is_in_the_crosswalk():
    crosswalk = {r["gene_id"] for r in _tsv(CROSSWALK)}
    rows = _tsv(STUDY_DIR / f"{STUDY_ID}_{CID}_dge_standardized.tsv")
    assert {r["gene_id"] for r in rows} <= crosswalk


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    rows = _tsv(STUDY_DIR / "fastq_ncbi_provenance.tsv")
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], m) for r in samplesheet for m in ("1", "2")
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = _tsv(STUDY_DIR / "replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {"H", "W"}
    assert all(r["passes"] == "True" for r in rows)


def test_every_mussel_is_m_coruscus(samplesheet):
    rows = _tsv(STUDY_DIR / "library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        assert row["mt_type"] == "coruscus"
        assert int(row["coruscus_specific_mt_kmers"]) > 1000 * int(row["galloprovincialis_specific_mt_kmers"])
        assert 50 < float(row["salmon_percent_mapped"]) < 56


def test_caveats_are_recorded(study):
    assert {"low_replication", "ambiguous_phenotype_definition", "single_timepoint"} <= set(study["quality_flags"])
    assert "species_assignment_unverified" not in study["quality_flags"]
    limitations = " ".join(study["limitations"].split())
    for text in ("Only the abstract was read", "presence/absence", "not yet in an orthogroup run",
                 "2,935 DEGs"):
        assert text in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_points_at_the_genbank_bundle():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*single_end\s*=\s*false\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'W'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'H'", text, re.M)
    for name in ("rna.fna", "genomic.gtf", "tx2gene.tsv"):
        assert f"data/reference/GCA_011752425.2/{name}" in text
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
