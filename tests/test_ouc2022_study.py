"""Curation tests for OUC2022_VPARA_CHALLENGE.

The first Pacific oyster Vibrio parahaemolyticus time course: digestive gland
and mantle sampled 0, 12 and 24 h after exposure, 3 oysters per tissue and
time point, paired-end RNA-seq (BioProject PRJNA748527, Ocean University of
China; no publication found). These tests pin the deposited design, the four
prespecified comparisons against the 0 h group, the exposure-only
classification, the NCBI download provenance, that the committed runs are
the registered ones (paired-end full-length path, 3 vs 3, reference as
fetched), and the recorded caveats: the digestive gland composition confound
(gonad and muscle signal differ between 0 h and exposed libraries) that
removed the prespecified primary flag, and the missing time-matched controls.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "OUC2022_VPARA_CHALLENGE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
CODE = {"digestive_gland": "DG", "mantle": "M"}
COMPARISONS = {
    f"vparahaemolyticus_{h}h_vs_0h_{tissue}": (tissue, f"{CODE[tissue]}_0", f"{CODE[tissue]}_{h}")
    for tissue in CODE
    for h in (12, 24)
}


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


def test_design_is_eighteen_libraries_from_eighteen_biosamples(samplesheet):
    provenance = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert provenance["bioproject"] == "PRJNA748527"
    assert len(samplesheet) == provenance["n_runs"] == 18
    assert len({r["sample_accession"] for r in samplesheet}) == 18
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    tissue = {"DG": "Digestive gland", "M": "Mantle"}
    for row in samplesheet:
        m = re.fullmatch(r"(DG|M)_(0|12|24)_([123])", row["sample_id"])
        assert m, row["sample_id"]
        assert row["condition"] == f"{m.group(1)}_{m.group(2)}"
        assert row["tissue"] == tissue[m.group(1)]
    assert Counter(r["condition"] for r in samplesheet) == {
        f"{c}_{h}": 3 for c in ("DG", "M") for h in (0, 12, 24)
    }


def test_four_exposure_only_comparisons_and_none_is_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(COMPARISONS)
    for cid, comp in comps.items():
        assert comp["tissue"] == COMPARISONS[cid][0]
        assert comp["stressor_standardized"] == "pathogen_challenge"
        assert comp["phenotype"] == "disease_susceptibility"
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["sample_size"] == 6 and comp["biological_replicates"] == 3
        assert (REPO_ROOT / comp["results_file"]).exists()
        # The prespecified primary (24 h digestive gland) failed composition QC
        # and nothing was promoted after results were seen.
        assert comp["meta_analysis_primary"] is False
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison", sorted(COMPARISONS))
def test_the_committed_run_is_the_one_registered(comparison):
    """Paired-end full-length path, no covariates, 3 vs 3, reference as fetched."""
    _, control, treatment = COMPARISONS[comparison]
    path = STUDY_DIR / f"{STUDY_ID}_{comparison}_workflow_manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["single_end"] is False
    assert manifest["parameters"]["control_levels"] == [control]
    assert manifest["parameters"]["treatment_levels"] == [treatment]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 6
    assert manifest["deseq2_design"]["residual_df"] == 4
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """All 18 runs came from NCBI fastq-dump, mates 1 and 2."""
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert len(rows) == 36
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], mate) for r in samplesheet for mate in ("1", "2")
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {f"{c}_{h}" for c in ("DG", "M") for h in (0, 12, 24)}
    assert all(r["passes"] == "True" for r in rows)


def test_composition_qc_shows_the_digestive_gland_confound(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    by = {r["sample_id"]: r for r in rows}
    for row in rows:
        assert float(row["salmon_percent_mapped"]) + float(row["percent_mitochondrial_200k"]) <= 100
        # Species: C. gigas mitochondrial k-mers outnumber C. angulata ones.
        assert int(row["gigas_specific_mt_kmers"]) > 20 * int(row["angulata_specific_mt_kmers"])
    vit = {s: float(r["vitellogenin_cpm"]) for s, r in by.items()}
    dg0 = [f"DG_0_{i}" for i in (1, 2, 3)]
    exposed = [f"DG_{h}_{i}" for h in (12, 24) for i in (1, 2, 3)]
    assert max(vit[s] for s in dg0) < 100
    assert sum(vit[s] > 1000 for s in exposed) == 4
    # No gonad signal in mantle.
    assert max(v for s, v in vit.items() if s.startswith("M_")) < 1000


def test_caveats_are_recorded(study):
    assert {"low_replication", "ambiguous_phenotype_definition"} <= set(study["quality_flags"])
    limitations = " ".join(study["limitations"].split())
    for text in ("Exposure only", "No time-matched controls", "Unpublished",
                 "Digestive gland composition confound", "Sex not recorded",
                 "No primary comparison"):
        assert text in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_runs_the_paired_end_full_length_path():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert not re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'DG_0'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'DG_24'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
