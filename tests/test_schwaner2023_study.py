"""Curation tests for SCHWANER2023_OA_EARLY_LIFE.

The fifth real hard clam (Mercenaria mercenaria) study and the second hard
clam acidification study: one hatchery cohort reared from fertilization in
acidified (pH ~7.5) or control (pH ~7.9) seawater and sampled whole at 2
days, 32 days, 5 months and 10 months, 4 libraries per age and arm. These
tests pin the age x treatment design taken from the sample aliases, the
prespecified primary comparison (2-day larvae), the exposure-only
classification, the NCBI download provenance, that all four committed runs
are the registered ones (full-length path, 4 vs 4, reference as fetched),
and the recorded library-composition caveat: most reads are mitochondrial.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "SCHWANER2023_OA_EARLY_LIFE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
AGES = {
    "oa_vs_ambient_2d_larva": ("2d", "whole_larva", "larva"),
    "oa_vs_ambient_32d_spat": ("32d", "whole_animal", "spat"),
    "oa_vs_ambient_5mo_juvenile": ("5mo", "whole_animal", "juvenile"),
    "oa_vs_ambient_10mo_juvenile": ("10mo", "whole_animal", "juvenile"),
}
PRIMARY = "oa_vs_ambient_2d_larva"
GROUPS = tuple(f"{arm}_{age}" for age, _, _ in AGES.values() for arm in ("A", "E"))


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def ena_provenance():
    return json.loads((STUDY_DIR / "ena_provenance.json").read_text())


def _manifest(comparison_id):
    path = STUDY_DIR / f"{STUDY_ID}_{comparison_id}_workflow_manifest.json"
    return json.loads(path.read_text())


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_conditions_come_from_aliases(samplesheet, ena_provenance):
    assert ena_provenance["bioproject"] == "PRJNA887747"
    assert len(samplesheet) == ena_provenance["n_runs"] == ena_provenance["n_samples"] == 32
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    for row in samplesheet:
        m = re.fullmatch(r"C(2d|32d|5mo|10mo)(A|E)([1-4])", row["sample_alias"])
        assert m, row["sample_alias"]
        assert row["sample_id"] == row["sample_alias"]
        assert row["age"] == m.group(1) and row["treatment"] == m.group(2)
        assert row["condition"] == f"{m.group(2)}_{m.group(1)}"
        assert row["dev_stage"] == ("Larvae" if m.group(1) == "2d" else "Juvenile")


def test_four_libraries_per_age_and_arm(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == dict.fromkeys(GROUPS, 4)
    assert len({r["sample_accession"] for r in samplesheet}) == 32
    assert len({r["run_accession"] for r in samplesheet}) == 32


def test_two_day_larvae_are_primary_and_all_are_exposure_only(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(AGES)
    assert [c for c in comps if comps[c].get("meta_analysis_primary")] == [PRIMARY]
    for cid, comp in comps.items():
        _, tissue, stage = AGES[cid]
        assert comp["tissue"] == tissue
        assert comp["life_stage"] == stage
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["phenotype"] == "acidification_tolerance"
        assert comp["stressor_standardized"] == "ocean_acidification"
        assert comp["sample_size"] == 8 and comp["biological_replicates"] == 4


def test_all_comparisons_have_results(study):
    for comp in study["comparisons"]:
        assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("comparison_id", list(AGES))
def test_the_committed_runs_are_the_ones_registered(comparison_id):
    """Full-length path, no covariates, one age, 4 vs 4, reference as fetched."""
    manifest = _manifest(comparison_id)
    age = AGES[comparison_id][0]
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["control_levels"] == [f"A_{age}"]
    assert manifest["parameters"]["treatment_levels"] == [f"E_{age}"]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["length_model"].startswith("tximport")
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 8
    assert manifest["deseq2_design"]["residual_df"] == 6
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    assert manifest["warnings"] == []


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    """All 32 runs (64 files) came from NCBI fastq-dump; each has a SHA-256."""
    rows = _tsv("fastq_ncbi_provenance.tsv")
    runs = {r["run_accession"] for r in samplesheet}
    assert len(rows) == 64
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (run, mate) for run in runs for mate in ("1", "2")
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == set(GROUPS)
    assert all(r["passes"] == "True" for r in rows)


def test_library_composition_qc_covers_every_run(samplesheet):
    """Mitochondrial reads dominate every library; the table records it per run."""
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    mito = [float(r["percent_mitochondrial_R1_100k"]) for r in rows]
    mapped = [float(r["salmon_percent_mapped"]) for r in rows]
    assert min(mito) > 35 and max(mapped) < 50
    for row in rows:
        assert float(row["salmon_percent_mapped"]) + float(row["percent_mitochondrial_R1_100k"]) <= 100


def test_caveats_are_recorded(study):
    assert {"low_replication", "ambiguous_phenotype_definition"} <= set(study["quality_flags"])
    limitations = " ".join(study["limitations"].split())
    assert "One cohort sampled four times" in limitations
    assert "Mitochondrial transcripts take most of every library" in limitations
    assert "Library composition differs between arms" in limitations
    assert "On/off genes at 10 months" in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_runs_the_full_length_path_with_larvae_as_default():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert not re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'A_2d'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'E_2d'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
