"""Curation tests for PROESTOU2023_DERMO_TOLERANCE.

Poly(A) RNA-seq of C. virginica mantle 7 days after Perkinsus marinus
injection: four ABC/VIMS 2017 families (84, 89 tolerant; 90, 120 sensitive)
x four doses (PRJNA894694; Proestou et al. 2023). These tests pin the design
parsed from ENA against the paper's Table 1, the tolerance labels, the
prespecified comparisons and their run file, and the primaries.
"""
from __future__ import annotations

import csv
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "PROESTOU2023_DERMO_TOLERANCE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
RUN_DIR = STUDY_DIR / "run"

FAMILIES = {"F084": "tolerant", "F089": "tolerant", "F090": "sensitive", "F120": "sensitive"}
ALIAS_PREFIX = {"A": "F084", "B": "F089", "C": "F090", "I": "F120"}
# Paper Table 1: samples per family and dose.
TABLE1 = {f"{f}_{d}": 4 for f in FAMILIES for d in ("d6", "d7", "d8")}
TABLE1.update({f"{f}_ctl": 3 for f in FAMILIES})
TABLE1["F089_d7"] = 5

# comparison: (control levels, treatment levels, covariates, contrast_type, primary)
EXPECTED = {
    "tolerant_vs_sensitive_d8": ("F090_d8,F120_d8", "F084_d8,F089_d8", "",
                                 "phenotype_difference_under_exposure", True),
    "tolerant_vs_sensitive_control": ("F090_ctl,F120_ctl", "F084_ctl,F089_ctl", "",
                                      "baseline_phenotype_difference", True),
    "sensitive_d8_vs_control": ("F090_ctl,F120_ctl", "F090_d8,F120_d8", "family",
                                "exposure_response", True),
    "tolerant_d8_vs_control": ("F084_ctl,F089_ctl", "F084_d8,F089_d8", "family",
                               "exposure_response", False),
    "f084_vs_f090_d8": ("F090_d8", "F084_d8", "", "phenotype_difference_under_exposure", False),
    "f089_vs_f090_d8": ("F090_d8", "F089_d8", "", "phenotype_difference_under_exposure", False),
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


def test_design_matches_paper_table1(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA894694"
    assert len(samplesheet) == 61
    assert Counter(r["condition"] for r in samplesheet) == TABLE1
    manifest = _rows(STUDY_DIR / "fastq_manifest.tsv")
    assert len(manifest) == 122
    assert {r["run_accession"] for r in manifest} == {r["run_accession"] for r in samplesheet}


def test_labels_agree_with_alias_and_paper(samplesheet):
    for r in samplesheet:
        assert ALIAS_PREFIX[r["sample_alias"][0]] == r["family"]
        assert r["phenotype_group"] == FAMILIES[r["family"]]
        assert r["condition"] == f"{r['family']}_{r['dose']}"
        assert r["tissue"] == "mantle"
    design = _rows(STUDY_DIR / "design.tsv")
    assert len(design) == 61
    for d in design:
        # Title and Treatment attribute were cross-checked when design.tsv was built.
        assert d["family"][1:].lstrip("0") in d["sample_title"]
        assert d["treatment_deposited"] in d["sample_title"]


def test_comparisons_match_run_file(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(EXPECTED)
    run = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons.tsv")}
    assert set(run) == set(EXPECTED)
    for cid, (control, treatment, cov, ctype, primary) in EXPECTED.items():
        assert (run[cid]["control_level"], run[cid]["treatment_level"]) == (control, treatment)
        assert (run[cid]["covariates"] or "") == cov
        c = comps[cid]
        assert c["contrast_type"] == ctype
        assert bool(c.get("meta_analysis_primary")) is primary
        assert c["stressor_standardized"] == "pathogen_challenge"
        assert c["tissue"] == "mantle"


def test_one_primary_per_contrast_type(study):
    primaries = Counter(c["contrast_type"] for c in study["comparisons"] if c.get("meta_analysis_primary"))
    assert primaries == {"phenotype_difference_under_exposure": 1,
                         "baseline_phenotype_difference": 1, "exposure_response": 1}


def test_sample_sizes_match_the_sheet(study, samplesheet):
    n = Counter(r["condition"] for r in samplesheet)
    run = {r["comparison_id"]: r for r in _rows(RUN_DIR / "comparisons.tsv")}
    for c in study["comparisons"]:
        r = run[c["comparison_id"]]
        nc = sum(n[x] for x in r["control_level"].split(","))
        nt = sum(n[x] for x in r["treatment_level"].split(","))
        assert c["sample_size"] == nc + nt
        assert c["biological_replicates"] == min(nc, nt)


def test_phenotype_classes(study):
    for c in study["comparisons"]:
        if c["contrast_type"] == "exposure_response":
            assert (c["phenotype"], c["resilience_classification"]) == ("disease_susceptibility", "disease")
        else:
            # Tolerant families are always the treatment arm.
            assert (c["phenotype"], c["phenotype_direction"], c["resilience_classification"]) == (
                "disease_resistance", "increase", "resilience")
    assert "family_level_replication" in study["quality_flags"]
    assert "not parasite-free" in study["limitations"]


def test_config_defaults_to_the_primary():
    text = (STUDY_DIR.parent.parent.parent / "config" / f"{STUDY_ID}.config").read_text()
    assert "comparison_id = 'tolerant_vs_sensitive_d8'" in text
    assert "control_level   = 'F090_d8,F120_d8'" in text
    assert "treatment_level = 'F084_d8,F089_d8'" in text


# ---------------------------------------------------------------------------
# Results of the Klone run (2026-12-06) and the QC applied before harmonizing.
# ---------------------------------------------------------------------------
# comparison: (genes with a padj after independent filtering, padj < 0.05,
#              of which up in the treatment arm)
DGE_EXPECTED = {
    "tolerant_vs_sensitive_d8": (30078, 1421, 752),
    "tolerant_vs_sensitive_control": (29635, 1087, 586),
    "sensitive_d8_vs_control": (28736, 9213, 4829),
    "tolerant_d8_vs_control": (27831, 7602, 3874),
    "f084_vs_f090_d8": (26418, 3156, 2062),
    "f089_vs_f090_d8": (27167, 2474, 1412),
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
    assert "1,820" in study["limitations"]
    assert "No library excluded" in study["provenance"]["curation_notes"]


@pytest.mark.parametrize("comparison_id", sorted(DGE_EXPECTED))
def test_dge_counts(comparison_id):
    rows = _dge(comparison_id)
    tested = [r for r in rows if r["padj"] not in ("", "NA", "nan")]
    sig = _significant(rows)
    up = sum(v > 0 for v in sig.values())
    assert (len(tested), len(sig), up) == DGE_EXPECTED[comparison_id]


def test_paper_reproduction_pattern():
    """As in the paper: most hits |log2FC| > 1, more up than down in the tolerant family."""
    for cid in ("f084_vs_f090_d8", "f089_vs_f090_d8"):
        sig = _significant(_dge(cid))
        assert sum(abs(v) > 1 for v in sig.values()) / len(sig) > 0.9
        assert sum(v > 0 for v in sig.values()) > sum(v < 0 for v in sig.values())


def test_baseline_family_difference_is_shared_with_challenge():
    d8 = _significant(_dge("tolerant_vs_sensitive_d8"))
    ctl = _significant(_dge("tolerant_vs_sensitive_control"))
    shared = set(d8) & set(ctl)
    assert len(shared) == 338
    assert all((d8[g] > 0) == (ctl[g] > 0) for g in shared)


@pytest.mark.parametrize("comparison_id", sorted(EXPECTED))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json").read_text())
    control, treatment, cov, _, _ = EXPECTED[comparison_id]
    params = manifest["parameters"]
    assert params["single_end"] is False and params["tag_seq"] is False
    assert params["control_levels"] == control.split(",")
    assert params["treatment_levels"] == treatment.split(",")
    assert not params.get("exclude_samples")
    design = manifest["deseq2_design"]
    n = sum(TABLE1[x] for x in (control + "," + treatment).split(","))
    assert design["n_libraries_or_units"] == n
    if cov:
        assert design["design"] == "~family + condition"
        assert design["covariates_used"] == ["family"]
        assert design["residual_df"] == n - 3
    else:
        assert design["design"] == "~condition"
        assert design["residual_df"] == n - 2
    assert not design.get("exclude_genes")   # poly-A libraries
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_dispersion_passes_in_every_group():
    rows = _rows(STUDY_DIR / "replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == set(TABLE1)
    assert all(r["passes"] == "True" and float(r["median_dispersion"]) > 0.025 for r in rows)


def test_library_qc_tables_cover_every_library_without_exclusion(samplesheet):
    rrna = _rows(STUDY_DIR / "rrna_fraction_qc.tsv")
    assert {r["run_accession"] for r in rrna} == {r["run_accession"] for r in samplesheet}
    assert all(r["excluded"] == "False" for r in rrna)
    assert all(55 < float(r["percent_mapped"]) < 90 for r in rrna)
    assert all(float(r["percent_rrna_of_quantified"]) < 10 for r in rrna)
    pca = _rows(STUDY_DIR / "library_quality_pca.tsv")
    assert {r["sample_id"] for r in pca} == {r["sample_id"] for r in rrna}
