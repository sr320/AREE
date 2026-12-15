"""Curation tests for DEWIT2018_OA_SHELL_TIMECOURSE.

Pacific oyster embryos and larvae at low vs ambient aragonite saturation,
sampled 6-18 h post fertilization in two spawns (PRJNA306408; De Wit et al.
2018). These tests pin the design read from the sample aliases, the five
prespecified per-time-point comparisons with spawn as a covariate, that the
committed runs are the registered ones, the NCBI download provenance, the
replicate, jar and library QC, and the recorded caveats (developmental
delay, bacterial RNA in NET1 libraries, pseudo-replicated jars).
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "DEWIT2018_OA_SHELL_TIMECOURSE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
HOURS = ("14", "16", "10", "12", "18")
# hpf: (libraries, residual df, genes at padj < 0.05, of them higher at low omega)
EXPECTED = {
    "14": (8, 5, 913, 350),
    "16": (7, 4, 24, 5),
    "10": (8, 5, 147, 44),
    "12": (8, 5, 91, 19),
    "18": (8, 5, 380, 189),
}


def _cid(h):
    return f"low_omega_vs_ambient_{h}hpf"


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    return _tsv("samplesheet.tsv")


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_read_from_the_sample_aliases(samplesheet):
    assert len(samplesheet) == 51
    assert {r["library_layout"] for r in samplesheet} == {"SINGLE"}
    for row in samplesheet:
        m = re.fullmatch(r"(NET[13])_(\d\d)(?:([CT])([AB])|([AB]))", row["sample_alias"])
        assert m, row["sample_alias"]
        assert row["culture"] == m.group(1)
        if m.group(2) == "00":
            assert row["condition"] == "NA_00"
        else:
            assert row["condition"] == f"{m.group(3)}_{m.group(2)}"
    counts = Counter(r["condition"] for r in samplesheet)
    assert counts["C_16"] == 3 and counts["NA_00"] == 4
    assert all(n == 4 for c, n in counts.items() if c not in ("C_16", "NA_00"))
    assert "NET3_16CA" not in {r["sample_alias"] for r in samplesheet}


def test_five_comparisons_with_14hpf_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {_cid(h) for h in HOURS}
    assert [c["comparison_id"] for c in study["comparisons"] if c.get("meta_analysis_primary")] == [_cid("14")]
    for h, comp in ((h, comps[_cid(h)]) for h in HOURS):
        assert comp["stressor_standardized"] == "ocean_acidification"
        assert comp["sample_size"] == EXPECTED[h][0]
        expected_class = "resilience" if h in ("14", "16") else "exposure_only"
        assert comp["resilience_classification"] == expected_class
        assert comp["results_file"] == f"data/studies/{STUDY_ID}/{STUDY_ID}_{_cid(h)}_dge_standardized.tsv"
        assert (REPO_ROOT / comp["results_file"]).exists()


def test_config_runs_single_end_with_spawn_covariate():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*covariates\s*=\s*'culture'", text, re.M)
    assert "GCF_963853765.1" in text


@pytest.mark.parametrize("h", HOURS)
def test_committed_run_is_the_one_registered(h):
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{_cid(h)}_workflow_manifest.json").read_text())
    params = manifest["parameters"]
    assert params["single_end"] is True and params["tag_seq"] is False
    assert params["control_levels"] == [f"C_{h}"] and params["treatment_levels"] == [f"T_{h}"]
    design = manifest["deseq2_design"]
    assert design["design"] == "~culture + condition"
    assert design["covariates_used"] == ["culture"]
    assert (design["n_libraries_or_units"], design["residual_df"]) == EXPECTED[h][:2]
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


@pytest.mark.parametrize("h", HOURS)
def test_de_counts_are_pinned(h):
    rows = _tsv(f"{STUDY_ID}_{_cid(h)}_dge_standardized.tsv")
    hits = [r for r in rows if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05]
    assert len(hits) == EXPECTED[h][2]
    assert sum(float(r["log2FoldChange"]) > 0 for r in hits) == EXPECTED[h][3]


def test_study_is_harmonized_with_warnings(study):
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"
    assert {"unbalanced_design", "family_level_replication"} <= set(study["quality_flags"])


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert len(rows) == 51
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    expected = {r["run_accession"]: r["read_count"] for r in samplesheet}
    for row in rows:
        assert row["source"] == "NCBI SRA" and row["mate"] == "0"
        assert row["read_count_observed"] == row["read_count_expected"] == expected[row["run_accession"]]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_passes_for_all_ten_groups():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {f"{a}_{h}" for a in "CT" for h in HOURS}
    assert all(r["passes"] == "True" for r in rows)


def test_jar_dispersion_shows_pseudo_replication():
    rows = _tsv("jar_dispersion_qc.tsv")
    assert len(rows) == 19
    assert sum(r["below_0.005"] == "True" for r in rows) == 12


def test_library_composition_covers_all_51_and_flags_bacterial_rna(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    assert sum(r["in_comparison"] == "True" for r in rows) == 39
    low = {r["sample_id"] for r in rows if float(r["salmon_percent_mapped"]) < 30}
    assert low == {f"NET1_{s}" for s in ("06TA", "10CB", "10TA", "10TB", "14CA", "14TB", "16CA", "18CA")}
    for row in rows:
        bacterial = int(row["bacterial_16s_motif_reads_per_100k"])
        if row["sample_id"] in low:
            assert bacterial > 3000
        elif row["culture"] == "NET3":
            assert float(row["salmon_percent_mapped"]) > 40 and bacterial < 50


def test_checks_and_caveats_are_recorded(study):
    header = STUDY_PATH.read_text().split("study_id:")[0]
    for text in ("CHECK 1, TIME LABELS: passed", "CHECK 2, TREATMENT DIRECTION: passed",
                 "CHECK 3, PSEUDO-REPLICATION", "CHECK 4, LIBRARY QC", "NET1_10CA kept"):
        assert text in " ".join(header.replace("#", " ").split())
    limitations = " ".join(study["limitations"].split())
    assert "bacterial RNA" in limitations and "16 hpf (24 genes) is not" in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes
