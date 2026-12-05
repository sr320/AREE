"""Curation tests for KAPSENBERG2022_OA_LARVAE.

Mediterranean mussel (Mytilus galloprovincialis) mid-trochophore larvae from
four pH regimes, three culture vessels each, ~60,000 larvae per library
(Kapsenberg et al. 2022, PRJNA776346). The treatment labels are not
deposited; they were decoded from the authors' DEG_commands.R. These tests
pin that decoding, the four prespecified comparisons, the prespecified label
check (the primary reproduces the paper's mostly-up-at-low-pH direction), and
the QC behind passed_with_warnings: dispersion under the single-animal floor
(pooling) without the pseudo-replicate signature, and no exclusions.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "KAPSENBERG2022_OA_LARVAE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"

# Decoded from DEG_commands.R: LK-1..12 in order into groups A-D, three each.
DECODED = {
    "A": ("ph74_stable", "7.4", "7.4", range(1, 4)),
    "B": ("ph81_stable", "8.1", "8.1", range(4, 7)),
    "C": ("ph74_var", "7.4", "8.1", range(7, 10)),
    "D": ("ph81_var", "8.1", "7.4", range(10, 13)),
}

# comparison_id -> (control levels, treatment levels, n)
LEVELS = {
    "lowph_at_sampling": (["ph81_stable", "ph74_var"], ["ph74_stable", "ph81_var"], 12),
    "stable74_vs_stable81": (["ph81_stable"], ["ph74_stable"], 6),
    "troch74_vs_stable81": (["ph81_stable"], ["ph81_var"], 6),
    "stable74_vs_troch81": (["ph74_var"], ["ph74_stable"], 6),
}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _manifest(comparison_id):
    path = STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json"
    return json.loads(path.read_text())


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_samplesheet_carries_the_decoded_labels():
    rows = _tsv("samplesheet.tsv")
    assert len(rows) == 12 and len({r["run_accession"] for r in rows}) == 12
    for row in rows:
        n = int(re.fullmatch(r"LK-(\d+)", row["sample_alias"]).group(1))
        regime, start, sampling, numbers = DECODED[row["author_group"]]
        assert n in numbers
        assert row["condition"] == row["regime"] == regime
        assert (row["start_ph"], row["sampling_ph"]) == (start, sampling)
        assert row["library_layout"] == "PAIRED"
    assert Counter(r["condition"] for r in rows) == {v[0]: 3 for v in DECODED.values()}


def test_comparisons_and_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    assert {cid for cid, c in comps.items() if c.get("meta_analysis_primary")} == {"lowph_at_sampling"}
    for cid, comp in comps.items():
        assert comp["sample_size"] == LEVELS[cid][2]
        assert comp["stressor_standardized"] == "ocean_acidification"
        assert comp["phenotype"] == "acidification_tolerance"
        assert comp["phenotype_direction"] == "decrease"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["tissue"] == "whole_larva" and comp["life_stage"] == "larva"
        assert not comp.get("excluded_samples")
        assert (REPO_ROOT / comp["results_file"]).exists()


def test_label_check_reproduces_the_papers_direction():
    """Prespecified: a small DEG set, overwhelmingly up at low pH."""
    path = STUDY_DIR / f"{STUDY_ID}_lowph_at_sampling_dge_standardized.tsv"
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tested = [r for r in rows if r["padj"] not in ("", "NA", "nan")]
    sig = [r for r in tested if float(r["padj"]) < 0.05]
    assert len(sig) == 98 and len(tested) == 26447
    assert len(sig) / len(tested) < 0.01
    up = sum(float(r["log2FoldChange"]) > 0 for r in sig)
    assert up == 78 and up / len(sig) >= 0.75


def test_qc_status_and_flags(study):
    assert study["species"] == "Mytilus galloprovincialis"
    assert study["qc_status"] == "passed_with_warnings"
    assert study["analysis_status"] == "harmonized"
    assert {"species_assignment_unverified", "low_replication", "single_timepoint"} <= set(study["quality_flags"])
    assert "dispersion" in study["limitations"] and "inferred" in study["limitations"]
    assert "treated as verified" in study["provenance"]["curation_notes"]


def test_dispersion_is_below_the_floor_in_every_group():
    """Recorded, not hidden: the pooling explanation is a curator decision."""
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {v[0] for v in DECODED.values()}
    assert all(r["passes"] == "False" for r in rows)
    assert all(0.001 <= float(r["median_dispersion"]) < 0.005 for r in rows)


def test_library_qc_tables_cover_every_library_without_exclusion():
    rrna = _tsv("rrna_fraction_qc.tsv")
    assert len(rrna) == 12 and all(r["excluded"] == "False" for r in rrna)
    assert all(45 < float(r["percent_mapped"]) < 65 for r in rrna)
    assert all(float(r["percent_rrna_of_quantified"]) < 10 for r in rrna)
    pca = _tsv("library_quality_pca.tsv")
    assert len(pca) == 12 and {r["sample_id"] for r in pca} == {r["sample_id"] for r in rrna}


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
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_staged_fastq_was_verified():
    rows = _tsv("fastq_staged.tsv")
    assert len(rows) == 24 and len({r["run_accession"] for r in rows}) == 12


def test_config_defaults_to_the_paired_end_primary():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*single_end\s*=\s*true", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'ph81_stable,ph74_var'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'ph74_stable,ph81_var'", text, re.M)
    assert re.search(r"^\s*reads\s*=\s*'data/raw/KAPSENBERG2022_OA_LARVAE/SRR\*_\{1,2\}\.fastq\.gz'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
