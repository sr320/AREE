"""Curation tests for DOWNEYWALL2020_OA_MBDBS.

MBD-BS of C. virginica mantle edge after 9 or 80 days at control or high
pCO2 (PRJNA594029; Downey-Wall et al. 2020), the same oysters as
DOWNEYWALL2020_OA_RNASEQ. These tests pin the design parsed from ENA against
the authors' metadata, the methylKit sheets, the prespecified comparisons
(matching the RNA-seq ones) and their run files.
"""
from __future__ import annotations

import csv
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "DOWNEYWALL2020_OA_MBDBS"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN_DIR = STUDY_DIR / "run"

GROUPS = {"control_d9": 6, "control_d80": 5, "oa_d9": 6, "oa_d80": 6}
# comparison: (control level, treatment level, methylKit sheet, primary)
EXPECTED = {
    "oa_vs_control_d80": ("control_d80", "oa_d80", "methylkit_samplesheet.csv", True),
    "oa_vs_control_d9": ("control_d9", "oa_d9", "methylkit_samplesheet_oa_vs_control_d9.csv", False),
}


def _rows(path, delimiter="\t"):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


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


def test_design_matches_deposit_and_authors(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA594029"
    assert Counter(r["condition"] for r in samplesheet) == GROUPS
    for r in samplesheet:
        assert r["pco2"] == ("2600 uatm" if r["pco2_group"] == "oa" else "500 uatm")
        assert r["exposure_day"] == r["day"][1:]
        assert r["condition"] == f"{r['pco2_group']}_{r['day']}"
        assert r["instrument_model"] == "Illumina HiSeq 1500"
    manifest = _rows(STUDY_DIR / "fastq_manifest.tsv")
    assert len(manifest) == 46
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}


def test_same_oysters_as_the_rnaseq_less_17099(samplesheet):
    rna = _rows(DATA_DIR / "studies" / "DOWNEYWALL2020_OA_RNASEQ" / "samplesheet.tsv")
    rna_ids = {r["sample_alias"]: r["condition"] for r in rna}
    ids = {r["sample_alias"]: r["condition"] for r in samplesheet}
    assert set(rna_ids) - set(ids) == {"AE17_17099"}
    assert all(rna_ids[k] == v for k, v in ids.items())
    design = _rows(STUDY_DIR / "design.tsv")
    assert "17099" not in {r["isolate"] for r in design}
    assert len(design) == 23


@pytest.mark.parametrize("comparison_id", sorted(EXPECTED))
def test_methylkit_sheets_code_the_contrast(comparison_id, samplesheet):
    control, treatment, sheet, _ = EXPECTED[comparison_id]
    rows = _rows(STUDY_DIR / sheet, delimiter=",")
    cond = {r["run_accession"]: r["condition"] for r in samplesheet}
    assert Counter(cond[r["sample_id"]] for r in rows) == {control: GROUPS[control], treatment: GROUPS[treatment]}
    for r in rows:
        assert r["treatment"] == ("1" if cond[r["sample_id"]] == treatment else "0")


def test_comparisons_match_run_files_and_the_rnaseq(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(EXPECTED)
    run = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons.tsv")}
    cpg = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons_cpg.tsv")}
    rna = yaml.safe_load((STUDIES_DIR / "DOWNEYWALL2020_OA_RNASEQ.yaml").read_text())
    rna_comps = {c["comparison_id"]: c for c in rna["comparisons"]}
    assert set(run) == set(EXPECTED) == set(rna_comps)
    for cid, (control, treatment, sheet, primary) in EXPECTED.items():
        assert run[cid]["sample_sheet"] == f"data/studies/{STUDY_ID}/{sheet}"
        assert cpg[f"{cid}_cpg_methylkit"]["sample_sheet"] == run[cid]["sample_sheet"]
        c = comps[cid]
        for key in ("contrast_type", "resilience_classification", "stressor_standardized",
                    "phenotype", "tissue", "life_stage", "exposure_duration"):
            assert c[key] == rna_comps[cid][key]
        assert bool(c.get("meta_analysis_primary")) is primary
        assert c["sample_size"] == GROUPS[control] + GROUPS[treatment]
        assert c["biological_replicates"] == min(GROUPS[control], GROUPS[treatment])


def test_config_defaults_to_the_primary():
    text = (STUDY_DIR.parent.parent.parent / "config" / f"{STUDY_ID}.config").read_text()
    assert "comparison_id     = 'oa_vs_control_d80'" in text
    assert f"sample_sheet = 'data/studies/{STUDY_ID}/methylkit_samplesheet.csv'" in text
    assert "dmr_engine        = 'limma'" in text


def test_mbd_enrichment_is_a_stated_limitation(study):
    assert "MBD" in study["limitations"]
    assert "17099" in study["limitations"]


# comparison -> (units tested, CpGs in every library); pins the harmonized tables.
EXPECTED_UNITS = {
    "oa_vs_control_d80": (8355, 444720),
    "oa_vs_control_d9": (8125, 429454),
}


def test_library_qc_covers_every_run(samplesheet):
    qc = _rows(STUDY_DIR / "library_qc.tsv")
    assert {r["run_accession"] for r in qc} == {r["run_accession"] for r in samplesheet}
    for r in qc:
        assert 35 <= float(r["unique_mapping_pct"]) <= 50
        assert float(r["chh_methylation_pct"]) < 2
        assert float(r["chg_methylation_pct"]) < 2


def test_non_directional_settings_in_run_config():
    text = (RUN_DIR / "klone.config").read_text()
    assert "bismark_align_args = '--non_directional --score_min L,0,-0.6'" in text
    assert "--ignore 10 --ignore_r2 10 --ignore_3prime 1 --ignore_3prime_r2 1" in text


@pytest.mark.parametrize("comparison_id", sorted(EXPECTED_UNITS))
def test_null_results_recorded(comparison_id, study):
    import gzip

    n_units, n_cpgs = EXPECTED_UNITS[comparison_id]
    comp = {c["comparison_id"]: c for c in study["comparisons"]}[comparison_id]
    path = REPO_ROOT / comp["results_file"]
    with gzip.open(path, "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == n_units
    assert min(float(r["qvalue"]) for r in rows) > 0.05
    qc = _rows(STUDY_DIR / f"{STUDY_ID}_{comparison_id}_dmr_qc.tsv")[0]
    assert int(qc["n_significant_regions"]) == 0
    assert int(qc["n_candidate_regions"]) == n_units
    assert int(qc["n_cpgs_all_units"]) == n_cpgs
    assert qc["engine"] == "limma"
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json").read_text())
    assert manifest["comparison_id"] == comparison_id
    assert manifest["software_versions"]["TRIM_ALIGN_CHUNK"]["bismark"] == "0.24.2"


def test_curation_status_and_caveats(study):
    assert study["qc_status"] == "passed"
    assert study["analysis_status"] == "harmonized"
    assert "low_replication" in study["quality_flags"]
    assert "global CpG methylation" in study["limitations"]
    assert "not been run" in study["limitations"]
