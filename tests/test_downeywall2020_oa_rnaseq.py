"""Curation tests for DOWNEYWALL2020_OA_RNASEQ.

RNA-seq of C. virginica mantle edge after 9 or 80 days at control or high
pCO2 (PRJNA594029; Downey-Wall et al. 2020). These tests pin the design
parsed from ENA against the authors' metadata (tank, shelf, site), the
prespecified comparisons and their run file, the primary, and the Klone
run: DE counts, QC tables and the registered parameters.
"""
from __future__ import annotations

import csv
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "DOWNEYWALL2020_OA_RNASEQ"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN_DIR = STUDY_DIR / "run"

GROUPS = {"control_d9": 6, "control_d80": 6, "oa_d9": 6, "oa_d80": 6}
# comparison: (control level, treatment level, primary)
EXPECTED = {
    "oa_vs_control_d80": ("control_d80", "oa_d80", True),
    "oa_vs_control_d9": ("control_d9", "oa_d9", False),
}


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


def test_design_matches_deposit_and_authors(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA594029"
    assert Counter(r["condition"] for r in samplesheet) == GROUPS
    for r in samplesheet:
        # Deposited BioSample attributes agree with the authors' metadata.
        assert r["pco2"] == ("2600 uatm" if r["pco2_group"] == "oa" else "500 uatm")
        assert r["exposure_day"] == r["day"][1:]
        assert r["condition"] == f"{r['pco2_group']}_{r['day']}"
        assert r["sample_alias"] == f"AE17_{r['sample_id'].split('_')[1]}"
    manifest = _rows(STUDY_DIR / "fastq_manifest.tsv")
    assert len(manifest) == 48
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}


def test_oysters_are_near_tank_level_replicates(samplesheet):
    """One oyster per tank in every cell except control day 80 (two from tank 5)."""
    for cond in GROUPS:
        tanks = Counter(r["tank_id"] for r in samplesheet if r["condition"] == cond)
        if cond == "control_d80":
            assert tanks["5"] == 2 and len(tanks) == 5
        else:
            assert len(tanks) == 6 and set(tanks.values()) == {1}
    # Shelf is nested in treatment.
    shelves = {g: {r["shelf"] for r in samplesheet if r["pco2_group"] == g} for g in ("control", "oa")}
    assert shelves == {"control": {"1", "2"}, "oa": {"4", "6"}}


def test_comparisons_match_run_file(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(EXPECTED)
    run = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons.tsv")}
    assert set(run) == set(EXPECTED)
    for cid, (control, treatment, primary) in EXPECTED.items():
        assert (run[cid]["control_level"], run[cid]["treatment_level"]) == (control, treatment)
        assert not run[cid]["covariates"]
        c = comps[cid]
        assert c["contrast_type"] == "exposure_response"
        assert c["resilience_classification"] == "exposure_only"
        assert c["stressor_standardized"] == "ocean_acidification"
        assert c["tissue"] == "mantle"
        assert bool(c.get("meta_analysis_primary")) is primary
        assert c["sample_size"] == GROUPS[control] + GROUPS[treatment]
        assert c["biological_replicates"] == min(GROUPS[control], GROUPS[treatment])


def test_config_defaults_to_the_primary():
    text = (STUDY_DIR.parent.parent.parent / "config" / f"{STUDY_ID}.config").read_text()
    assert "comparison_id = 'oa_vs_control_d80'" in text
    assert "control_level   = 'control_d80'" in text
    assert "treatment_level = 'oa_d80'" in text


# ---------------------------------------------------------------------------
# Results of the Klone run (fetch 43891550, run 43891552), 2026-12-06.
# comparison: (genes tested = non-NA padj, padj < 0.05, up at high pCO2)
DGE_EXPECTED = {
    "oa_vs_control_d80": (27802, 76, 42),
    "oa_vs_control_d9": (28568, 156, 80),
}


def _dge(comparison_id):
    return _rows(STUDY_DIR / f"{STUDY_ID}_{comparison_id}_dge_standardized.tsv")


def _significant(rows):
    return {r["gene_id"]: float(r["log2FoldChange"]) for r in rows
            if r["padj"] not in ("", "NA", "nan") and float(r["padj"]) < 0.05}


def test_qc_status_and_results_files(study):
    assert study["qc_status"] == "passed_with_warnings"
    assert study["analysis_status"] == "harmonized"
    for c in study["comparisons"]:
        expected = f"data/studies/{STUDY_ID}/{STUDY_ID}_{c['comparison_id']}_dge_standardized.tsv"
        assert c["results_file"] == expected
        assert (STUDY_DIR.parent.parent.parent / expected).exists()
    assert "presence/absence" in study["limitations"]
    assert "17005" in study["limitations"]
    assert "No library excluded" in study["provenance"]["curation_notes"]


@pytest.mark.parametrize("comparison_id", sorted(DGE_EXPECTED))
def test_dge_counts(comparison_id):
    rows = _dge(comparison_id)
    tested = [r for r in rows if r["padj"] not in ("", "NA", "nan")]
    sig = _significant(rows)
    up = sum(v > 0 for v in sig.values())
    assert (len(tested), len(sig), up) == DGE_EXPECTED[comparison_id]


def test_few_genes_replicate_across_days():
    """The paper found no DE gene; here only 3 hits are shared by the two days."""
    d80 = _significant(_dge("oa_vs_control_d80"))
    d9 = _significant(_dge("oa_vs_control_d9"))
    shared = set(d80) & set(d9)
    assert len(shared) == 3
    assert all((d80[g] > 0) == (d9[g] > 0) for g in shared)


@pytest.mark.parametrize("comparison_id", sorted(EXPECTED))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json").read_text())
    control, treatment, _ = EXPECTED[comparison_id]
    params = manifest["parameters"]
    assert params["single_end"] is False and params["tag_seq"] is False
    assert params["control_levels"] == [control]
    assert params["treatment_levels"] == [treatment]
    assert not params.get("exclude_samples")   # 17005 kept (see the YAML)
    design = manifest["deseq2_design"]
    n = GROUPS[control] + GROUPS[treatment]
    assert design["n_libraries_or_units"] == n
    assert design["design"] == "~condition"
    assert design["residual_df"] == n - 2
    assert not design.get("exclude_genes")   # poly-A libraries
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_dispersion_passes_in_every_group():
    rows = _rows(STUDY_DIR / "replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == set(GROUPS)
    assert all(r["passes"] == "True" and float(r["median_dispersion"]) > 0.025 for r in rows)


def test_library_qc_tables_cover_every_library_without_exclusion(samplesheet):
    rrna = _rows(STUDY_DIR / "rrna_fraction_qc.tsv")
    assert {r["run_accession"] for r in rrna} == {r["run_accession"] for r in samplesheet}
    assert all(r["excluded"] == "False" for r in rrna)
    assert all(75 < float(r["percent_mapped"]) < 81 for r in rrna)
    assert all(float(r["percent_rrna_of_quantified"]) < 7 for r in rrna)
    pca = _rows(STUDY_DIR / "library_quality_pca.tsv")
    assert {r["sample_id"] for r in pca} == {r["sample_alias"] for r in samplesheet}
    for k in ("PC1", "PC2", "PC3"):
        v = [float(r[k]) for r in pca]
        mean = sum(v) / len(v)
        sd = (sum((x - mean) ** 2 for x in v) / (len(v) - 1)) ** 0.5
        assert all(abs(x - mean) / sd < 3 for x in v)
