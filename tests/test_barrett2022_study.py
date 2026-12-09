"""Curation tests for BARRETT2022_HEAT_SALINITY.

Blue mussel (Mytilus edulis) gill RNA-seq from Kobbefjord, Greenland: six
days of repeated warm air exposure or lowered salinity (Barrett et al. 2022,
PRJEB48959). Reanalysed on Klone on 2026-12-01. These tests pin the four
prespecified 5 vs 5 comparisons against the 23 per mille / 5 C control, the
two pooling primaries, the stress_response classification, the runs that
were committed (including the GTF workaround their manifests record), and
the QC tables: replicate dispersion passes, rRNA is low, and Salmon mapping
is low and uneven across groups, which stays a stated limitation.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "BARRETT2022_HEAT_SALINITY"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
CONTROL = "23_percent_salinity_5"

# comparison_id -> (treatment level, stressor, phenotype, pooling primary)
COMPARISONS = {
    "heat_33c_vs_control": ("23_percent_salinity_33", "temperature", "thermal_tolerance", True),
    "heat_30c_vs_control": ("23_percent_salinity_30", "temperature", "thermal_tolerance", False),
    "low_salinity_15_vs_control": ("15_percent_salinity_5", "salinity", "salinity_tolerance", True),
    "very_low_salinity_5_vs_control": ("5_percent_salinity_5", "salinity", "salinity_tolerance", False),
}
ANALYSED_GROUPS = {CONTROL} | {v[0] for v in COMPARISONS.values()}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _manifest(comparison_id):
    path = STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json"
    return json.loads(path.read_text(encoding="utf-8"))


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_seven_groups_of_five(samplesheet):
    assert len(samplesheet) == 35
    assert len({r["sample_accession"] for r in samplesheet}) == 35
    groups = Counter(r["condition"] for r in samplesheet)
    assert len(groups) == 7 and set(groups.values()) == {5}
    assert set(groups) >= ANALYSED_GROUPS


def test_comparisons_classes_and_primaries(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(COMPARISONS)
    for cid, (_, stressor, phenotype, primary) in COMPARISONS.items():
        comp = comps[cid]
        assert comp["stressor_standardized"] == stressor
        assert comp["phenotype"] == phenotype
        assert bool(comp.get("meta_analysis_primary")) is primary
        assert comp["tissue"] == "gill"
        assert comp["sample_size"] == 10
        # Exposed vs unexposed animals; no animal's own tolerance was scored.
        assert comp["resilience_classification"] == "stress_response"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["phenotype_direction"] == "not_applicable"
        assert "excluded_samples" not in comp
        assert (REPO_ROOT / comp["results_file"]).exists()


def test_status_flags_and_stated_limitations(study):
    assert study["species"] == "Mytilus edulis"
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"
    assert {"species_assignment_unverified", "tank_level_replication", "single_timepoint"} <= set(
        study["quality_flags"]
    )
    limitations = study["limitations"]
    assert "Low and uneven mapping" in limitations
    assert "not characterized" in limitations
    assert "mixed pool of 10" in limitations
    notes = study["provenance"]["curation_notes"]
    assert "genomic.no_gene_lines.gtf" in notes and "conda" in notes


@pytest.mark.parametrize("comparison_id", sorted(COMPARISONS))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    manifest = _manifest(comparison_id)
    params = manifest["parameters"]
    assert params["control_levels"] == [CONTROL]
    assert params["treatment_levels"] == [COMPARISONS[comparison_id][0]]
    assert params["single_end"] is False and params["tag_seq"] is False
    assert (params.get("exclude_samples") or []) == []
    assert params["covariates"] == []
    design = manifest["deseq2_design"]
    assert design["design"] == "~condition"
    assert design["n_libraries_or_units"] == 10 and design["residual_df"] == 8
    assert manifest["warnings"] == []
    assert manifest["container_engine"] == "apptainer"
    versions = manifest["software_versions"]
    assert versions["SALMON_QUANT"]["salmon"] == "1.10.3"
    assert versions["DIFFERENTIAL_EXPRESSION_DESEQ2"]["bioconductor-deseq2"] == "1.50.2"


@pytest.mark.parametrize("comparison_id", sorted(COMPARISONS))
def test_manifest_records_the_gtf_workaround_and_an_unchanged_tx2gene(comparison_id):
    reference = _manifest(comparison_id)["reference"]
    assert reference["genome_assembly"] == "GCF_963676685.1"
    assert reference["gtf"].endswith("genomic.no_gene_lines.gtf")
    files = {f["name"]: f for f in reference["files"]}
    assert len(files["genomic.no_gene_lines.gtf"]["sha256"]) == 64
    # Gene-level counts come from tximport with the bundle's own files.
    assert files["tx2gene.tsv"]["matches_bundle_provenance"] is True
    assert files["rna.fna"]["matches_bundle_provenance"] is True


@pytest.mark.parametrize("comparison_id", sorted(COMPARISONS))
def test_standardized_tables_have_one_row_per_gene(comparison_id):
    rows = _tsv(f"{STUDY_ID}_{comparison_id}_dge_standardized.tsv")
    assert len(rows) > 20000
    assert len({r["gene_id"] for r in rows}) == len(rows)
    assert {"log2FoldChange", "lfcSE", "pvalue", "padj"} <= set(rows[0])


def _by_group(samplesheet, rows, column):
    condition = {r["run_accession"]: r["condition"] for r in samplesheet}
    groups: dict[str, list[float]] = {}
    for row in rows:
        groups.setdefault(condition[row["run_accession"]], []).append(float(row[column]))
    return groups


def test_mapping_is_low_and_uneven_and_stays_reported(samplesheet):
    rows = _tsv("salmon_mapping_qc.tsv")
    assert len(rows) == 25
    groups = _by_group(samplesheet, rows, "percent_mapped")
    assert set(groups) == ANALYSED_GROUPS
    rates = [v for values in groups.values() for v in values]
    assert 20 < min(rates) < 30 and 50 < max(rates) < 60
    # The control group maps least and the 5 per mille group most.
    assert max(groups[CONTROL]) < min(groups["5_percent_salinity_5"])


def test_rrna_does_not_explain_the_low_mapping(samplesheet):
    rows = _tsv("rrna_fraction_qc.tsv")
    assert len(rows) == 25
    assert {r["condition"] for r in rows} == ANALYSED_GROUPS
    assert max(float(r["percent_rrna"]) for r in rows) < 2


def test_replicate_dispersion_passes_in_every_analysed_group():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == ANALYSED_GROUPS
    assert all(r["n_samples"] == "5" and r["passes"] == "True" for r in rows)
    # Far above the technical-replicate range (below 0.005).
    assert min(float(r["median_dispersion"]) for r in rows) > 0.03


def test_config_defaults_to_the_thermal_primary():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*control_level\s*=\s*'23_percent_salinity_5'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'23_percent_salinity_33'", text, re.M)
    assert re.search(r"^\s*comparison_id\s*=\s*'heat_33c_vs_control'", text, re.M)
    # The bundle's own GTF stays the default; the Klone copy is a run setting.
    assert re.search(r"^\s*gtf\s*=\s*'data/reference/GCF_963676685.1/genomic.gtf'", text, re.M)
    klone = (STUDY_DIR / "run" / "klone.config").read_text(encoding="utf-8")
    assert "genomic.no_gene_lines.gtf" in klone
