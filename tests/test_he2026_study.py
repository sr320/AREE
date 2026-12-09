"""Curation tests for HE2026_HEAT_HARDENING_RECOVERY.

Thick-shell mussel (Mytilus coruscus) gill, heat-hardened vs control adults on
recovery days 1, 3, 7 and 11, 3 vs 3 per day, paired-end NovaSeq X RNA-seq
(He et al. 2026, Mar Biotechnol). Every SRA run interleaves the study's miRNA
single reads with the mRNA pairs; only the pairs are used. These tests pin the
deposited design, the four prespecified per-day comparisons and their
classification (days 1 and 3 resilience, days 7 and 11 exposure-only), the
split-3 download provenance, that each run kept transcript ids whole, that
every gene resolves through the M. coruscus crosswalk, and the curation
findings: one mussel per library, all 24 M. coruscus, and no consistent
hardening signature across days.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "HE2026_HEAT_HARDENING_RECOVERY"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
CROSSWALK = DATA_DIR / "reference" / "crosswalk" / "mcoru_gene_id_crosswalk.tsv"
DAYS = (1, 3, 7, 11)
# day: (genes tested, padj < 0.05, higher in hardened)
EXPECTED = {1: (35713, 51, 17), 3: (35777, 143, 95), 7: (35507, 170, 67), 11: (36035, 383, 250)}


def _cid(day: int) -> str:
    return f"hardened_vs_control_day{day}_gill"


def _tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    return _tsv(STUDY_DIR / "samplesheet.tsv")


@pytest.fixture(scope="module")
def results():
    return {d: _tsv(STUDY_DIR / f"{STUDY_ID}_{_cid(d)}_dge_standardized.tsv") for d in DAYS}


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_three_mussels_per_arm_per_day(samplesheet):
    provenance = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert provenance["bioproject"] == "PRJNA1510489"
    assert len(samplesheet) == 24
    assert {r["library_layout"] for r in samplesheet} == {"PAIRED"}
    assert Counter(r["condition"] for r in samplesheet) == {f"{d}_{a}": 3 for d in DAYS for a in "CT"}
    for row in samplesheet:
        assert row["sample_id"] == row["sample_alias"]
        assert row["sample_id"] == f"D{row['day']}_{row['sample_id'].split('_')[1]}_{row['arm']}"
        assert row["condition"] == f"{row['day']}_{row['arm']}"
        assert row["tissue"] == "gill"


def test_four_prespecified_comparisons(study):
    assert study["species"] == "Mytilus coruscus"
    assert study["genome_assembly"] == "MCOR1.1"
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {_cid(d) for d in DAYS}
    assert [c for c in comps if comps[c]["meta_analysis_primary"]] == [_cid(1)]
    for d in DAYS:
        c = comps[_cid(d)]
        assert c["stressor_standardized"] == "temperature"
        assert c["phenotype"] == "thermal_tolerance"
        assert c["contrast_type"] == "exposure_response"
        assert c["sample_size"] == 6 and c["biological_replicates"] == 3
        assert (REPO_ROOT / c["results_file"]).exists()
        if d in (1, 3):
            assert (c["resilience_classification"], c["phenotype_direction"]) == ("resilience", "increase")
        else:
            assert (c["resilience_classification"], c["phenotype_direction"]) == ("exposure_only", "not_applicable")
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("day", DAYS)
def test_each_run_is_paired_end_with_whole_transcript_ids(day):
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{_cid(day)}_workflow_manifest.json").read_text())
    params = manifest["parameters"]
    assert params["single_end"] is False and params["tag_seq"] is False
    assert params["control_levels"] == [f"{day}_C"] and params["treatment_levels"] == [f"{day}_T"]
    design = manifest["deseq2_design"]
    assert design["design"] == "~condition"
    assert design["n_libraries_or_units"] == 6 and design["residual_df"] == 4
    assert design["transcript_version_stripped"] is False
    assert manifest["warnings"] == []
    assert manifest["reference"]["genome_assembly"] == "GCA_011752425.2"


def test_result_counts_per_day(results):
    for day, rows in results.items():
        ids = [r["gene_id"] for r in rows]
        assert all(re.fullmatch(r"MCOR_\d+", g) for g in ids)
        sig = [r for r in rows if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05]
        up = sum(float(r["log2FoldChange"]) > 0 for r in sig)
        assert (len(ids), len(set(ids)), len(sig), up) == (EXPECTED[day][0], *EXPECTED[day])


def test_days_share_few_significant_genes(results):
    """The finding behind limitation 4: per-day lists barely overlap."""
    sig = {d: {r["gene_id"] for r in rows if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05}
           for d, rows in results.items()}
    for i, a in enumerate(DAYS):
        for b in DAYS[i + 1:]:
            assert len(sig[a] & sig[b]) <= 11


def test_every_gene_is_in_the_crosswalk(results):
    crosswalk = {r["gene_id"] for r in _tsv(CROSSWALK)}
    for rows in results.values():
        assert {r["gene_id"] for r in rows} <= crosswalk


def test_split3_download_provenance(samplesheet):
    rows = _tsv(STUDY_DIR / "fastq_ncbi_provenance.tsv")
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], m) for r in samplesheet for m in ("1", "2", "u")
    }
    by_run = {}
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert "--split-3" in row["tool"]
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])
        by_run.setdefault(row["run_accession"], {})[row["mate"]] = int(row["read_count_observed"])
    for sample in samplesheet:
        counts = by_run[sample["run_accession"]]
        assert counts["1"] == counts["2"]
        assert counts["1"] + counts["u"] == int(sample["read_count"])


def test_replicate_dispersion_qc_passes():
    rows = _tsv(STUDY_DIR / "replicate_dispersion_qc.tsv")
    assert {r["condition"] for r in rows} == {f"{d}_{a}" for d in DAYS for a in "CT"}
    assert all(r["passes"] == "True" for r in rows)


def test_every_mussel_is_m_coruscus(samplesheet):
    rows = _tsv(STUDY_DIR / "library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        assert row["mt_type"] == "coruscus"
        assert int(row["coruscus_specific_mt_kmers"]) > 100 * int(row["galloprovincialis_specific_mt_kmers"])
        assert 27 < float(row["salmon_percent_mapped"]) < 47


def test_caveats_are_recorded(study):
    assert {"low_replication", "ambiguous_phenotype_definition"} <= set(study["quality_flags"])
    assert "species_assignment_unverified" not in study["quality_flags"]
    limitations = " ".join(study["limitations"].split())
    for text in ("Only the abstract was read", "No consistent hardening signature", "presence/absence",
                 "D11_3_C", "miRNA single reads", "not yet in an orthogroup run"):
        assert text in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_points_at_the_genbank_bundle():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert re.search(r"^\s*single_end\s*=\s*false\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'1_C'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'1_T'", text, re.M)
    for name in ("rna.fna", "genomic.gtf", "tx2gene.tsv"):
        assert f"data/reference/GCA_011752425.2/{name}" in text
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
