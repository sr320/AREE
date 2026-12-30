"""Curation tests for DECICOMP2025_POMS_AGE_EMSEQ.

EM-seq arm of Ifremer's DECICOMP POMS age experiment (ENA PRJEB105019),
registered from deposited metadata. These tests pin the design parsed from
experiment_title and its agreement with the BioSample attributes, and the
curation decisions that are easy to erode later: individual oysters as
replicates with family as a block, the basal age contrast as primary (pairing
with DECICOMP2025_POMS_AGE), the R/S contrast flagged as ambiguous, the
metabolomics arm kept out of `accessions`, and the archived reanalysis (a null
for resistant vs susceptible; a few units in the age contrasts, which share
the 4-month arm and are confounded with cohort).
"""
from __future__ import annotations

import csv
import json
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "DECICOMP2025_POMS_AGE_EMSEQ"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
# comparison_id: (units, gene units, q < 0.05, q < 0.05 and >= 10 points)
EXPECTED_RESULTS = {
    "age28mo_vs_age4mo_basal": (66993, 25858, 6, 2),
    "age16mo_vs_age4mo_basal": (62884, 25347, 171, 3),
    "resistant_vs_susceptible_28mo_500hpc": (62860, 25374, 0, 0),
}
# The two adjacent NC_088854.1 tiles beyond 10 points in both age contrasts.
SHARED_TILES = {"TILE_NC_088854.1_34354001", "TILE_NC_088854.1_34355001"}
GROUP_PHENOTYPE = {"T0": "No infected (Basal)", "R": "Resistant", "S": "Susceptible"}
COHORT_AGE = {"C3": "4 months", "C7": "16 months", "C8": "28 months"}


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def ena_provenance():
    return json.loads((STUDY_DIR / "ena_provenance.json").read_text())


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_five_groups_of_six_per_family(samplesheet, ena_provenance):
    assert ena_provenance["bioproject"] == "PRJEB105019"
    assert ena_provenance["n_runs"] == len(samplesheet) == 60
    assert ena_provenance["library_layouts"] == ["PAIRED"]
    cells = Counter((r["condition"], r["family"]) for r in samplesheet)
    groups = {"C3_T0", "C7_T0", "C8_T0", "C8_R", "C8_S"}
    assert set(cells) == {(g, f) for g in groups for f in ("F14R", "H2D")}
    assert set(cells.values()) == {6}


def test_parsed_labels_agree_with_biosample_attributes(samplesheet):
    for r in samplesheet:
        assert r["condition"] == f"{r['cohort']}_{r['group']}"
        assert r["phenotype"] == GROUP_PHENOTYPE[r["group"]]
        assert r["age"] == COHORT_AGE[r["cohort"]]
        assert r["isolate"] == f"Family {r['family']}"
        assert r["sample_id"] == f"{r['family']}_{r['cohort']}_{r['group']}_S{r['replicate']}"


def test_methylkit_sheet_codes_primary_contrast_by_run(samplesheet):
    with open(STUDY_DIR / "methylkit_samplesheet.csv") as fh:
        coded = {r["sample_id"]: r["treatment"] for r in csv.DictReader(fh)}
    expected = {r["run_accession"]: "1" if r["condition"] == "C8_T0" else "0"
                for r in samplesheet if r["condition"] in ("C3_T0", "C8_T0")}
    assert coded == expected


def test_comparisons_and_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {"age28mo_vs_age4mo_basal", "age16mo_vs_age4mo_basal",
                          "resistant_vs_susceptible_28mo_500hpc"}
    assert [cid for cid, c in comps.items() if c.get("meta_analysis_primary")] == ["age28mo_vs_age4mo_basal"]
    for cid, c in comps.items():
        assert c["stressor_standardized"] == "pathogen_challenge"
        assert c["phenotype"] == "disease_resistance"
        assert c["resilience_classification"] == "resilience"
        assert c["sample_size"] == 24 and c["biological_replicates"] == 6
        assert c["results_file"] == (
            f"data/studies/{STUDY_ID}/{STUDY_ID}_{cid}_dmr_standardized.tsv.gz")
    assert "criteria not deposited" in comps["resistant_vs_susceptible_28mo_500hpc"]["phenotype_unit"]
    assert "ambiguous_phenotype_definition" in study["quality_flags"]


def test_reanalysis_harmonized_with_warnings(study):
    assert study["analysis_mode"] == "raw_reanalysis"
    assert study["analysis_status"] == "harmonized"
    # Warnings: M-bias from one library of 60, no per-library mapping or
    # coverage archived, and an unexplained genome-wide shift in 28 vs 4 months.
    assert study["qc_status"] == "passed_with_warnings"
    notes = study["provenance"]["curation_notes"]
    assert "ERR15996532" in notes and "48.6%" in notes
    # The age hits are associations with age cohort, never called validated.
    assert "not validated" in study["limitations"]
    assert "not a replication" in study["limitations"]


def test_individuals_are_replicates_blocked_by_family():
    config = (REPO_ROOT / "config" / f"{STUDY_ID}.config").read_text()
    params = config.split("params {", 1)[1].split("process {", 1)[0]
    assert "replicate_unit" not in params
    assert "block_by     = 'family'" in params
    assert "dmr_engine        = 'limma'" in params
    # The study config carries the extractor trimming the run used.
    klone = (STUDY_DIR / "run" / "klone.config").read_text()
    trim = "extractor_args    = '--ignore 2 --ignore_r2 12 --ignore_3prime 1 --ignore_3prime_r2 1'"
    assert trim in klone
    assert trim.replace("extractor_args    =", "extractor_args =") in params


@pytest.fixture(scope="module")
def archived(study):
    import gzip

    tables = {}
    for comp in study["comparisons"]:
        with gzip.open(REPO_ROOT / comp["results_file"], "rt") as fh:
            tables[comp["comparison_id"]] = list(csv.DictReader(fh, delimiter="\t"))
    return tables


def _significant(rows, min_diff=0.0):
    return {r["region_id"] for r in rows
            if float(r["qvalue"]) < 0.05 and abs(float(r["meth_diff_percent"])) >= min_diff}


@pytest.mark.parametrize("cid", sorted(EXPECTED_RESULTS))
def test_archived_results_are_family_blocked_limma(archived, cid):
    n_units, n_genes, n_q05, n_q05_10pt = EXPECTED_RESULTS[cid]
    rows = archived[cid]
    assert len(rows) == n_units
    genes = [r for r in rows if r["region_id"].startswith("GENE_")]
    assert len(genes) == n_genes and len({r["gene_id"] for r in genes}) == n_genes
    assert all(r["region_id"].startswith("TILE_") and r["annotation_context"] == "intergenic"
               for r in rows if not r["region_id"].startswith("GENE_"))
    assert {r["analysis_method"] for r in rows} == {"limma_blocked_pooled_genes"}
    # Poolable: every unit has a standard error and an unadjusted p-value.
    assert all(r["se_meth_diff_percent"] not in ("", "NA") for r in rows)
    assert all(r["pvalue"] not in ("", "NA") for r in rows)
    assert len(_significant(rows)) == n_q05
    assert len(_significant(rows, 10.0)) == n_q05_10pt
    with open(STUDY_DIR / f"{STUDY_ID}_{cid}_dmr_qc.tsv") as fh:
        qc = next(csv.DictReader(fh, delimiter="\t"))
    assert qc["engine"] == "limma" and qc["dmr_mode"] == "genes"
    assert qc["block_by"] == "family" and qc["n_blocks"] == "2"
    assert qc["n_samples"] == "24" and qc["n_replicate_units"] == "24"
    assert qc["n_candidate_regions"] == str(n_units)
    # The workflow counts q < 0.05 together with a 10-point difference.
    assert qc["qvalue_cutoff"] == "0.05" and qc["meth_diff_cutoff"] == "10"
    assert qc["n_significant_regions"] == str(n_q05_10pt)
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").read_text())
    assert manifest["warnings"] == []
    assert manifest["comparison_id"] == manifest["parameters"]["comparison_id"] == cid
    assert manifest["parameters"]["block_by"] == "family"
    assert manifest["parameters"]["extractor_args"] == (
        "--ignore 2 --ignore_r2 12 --ignore_3prime 1 --ignore_3prime_r2 1")


def test_resistant_vs_susceptible_is_a_null(archived):
    rows = archived["resistant_vs_susceptible_28mo_500hpc"]
    assert min(float(r["qvalue"]) for r in rows) > 0.38
    # Fewer small p-values than the 1% expected by chance.
    assert sum(float(r["pvalue"]) < 0.01 for r in rows) == 562 < 0.01 * len(rows)


def test_age_contrasts_share_their_hits_and_the_four_month_arm(archived, samplesheet):
    old, mid = archived["age28mo_vs_age4mo_basal"], archived["age16mo_vs_age4mo_basal"]
    # Every unit significant at 28 months is significant at 16 months too:
    # one observation against the same 4-month libraries, not a replication.
    assert _significant(old) <= _significant(mid)
    assert not any(r.startswith("GENE_") for r in _significant(old))
    assert _significant(old, 10.0) == SHARED_TILES
    assert _significant(mid, 10.0) == SHARED_TILES | {"GENE_LOC117681419"}
    sheets = {}
    for name in ("methylkit_samplesheet.csv", "methylkit_samplesheet_age16mo_vs_age4mo_basal.csv"):
        with open(STUDY_DIR / name) as fh:
            sheets[name] = {r["sample_id"] for r in csv.DictReader(fh) if r["treatment"] == "0"}
    four_month = {r["run_accession"] for r in samplesheet if r["condition"] == "C3_T0"}
    assert all(s == four_month for s in sheets.values())
    # The hits do not carry over to the resistance phenotype.
    rs = {r["region_id"]: r for r in archived["resistant_vs_susceptible_28mo_500hpc"]}
    assert all(float(rs[u]["qvalue"]) > 0.9 for u in _significant(mid, 10.0) if u in rs)


def test_age28_contrast_has_a_genome_wide_shift(archived):
    # Recorded as an unexplained QC warning: most units lean hyper at 28 months.
    with open(STUDY_DIR / f"{STUDY_ID}_age28mo_vs_age4mo_basal_standardize_qc.tsv") as fh:
        qc = next(csv.DictReader(fh, delimiter="\t"))
    assert (qc["n_hyper"], qc["n_hypo"]) == ("58394", "8599")


def test_metabolomics_arm_is_context_not_an_accession(study):
    accs = " ".join(str(v) for v in study["accessions"].values() if v)
    assert "MTBLS13463" not in accs
    assert "MTBLS13463" in study["citation"]
    assert study["accessions"]["bioproject"] == "PRJEB105019"
    # Published 2026-09-04 (Valdivieso et al., BMC Biol 24:253). This file
    # asserted doi is None while the record still carried the stale
    # "no publication" claim; corrected together with the record on 2026-12-24.
    assert study["accessions"]["doi"] == "10.1186/s12915-026-02722-4"


def test_fastq_manifest_covers_every_run_paired_with_md5s(samplesheet):
    with open(STUDY_DIR / "fastq_manifest.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    per_run = Counter(r["run_accession"] for r in rows)
    assert set(per_run) == {r["run_accession"] for r in samplesheet}
    assert set(per_run.values()) == {2}
    assert all(len(r["md5"]) == 32 and int(r["bytes"]) > 0 for r in rows)
    # ERR15996548 has no ENA-processed FASTQ; its submitted files are the only source.
    submitted = {r["run_accession"] for r in rows if r["source"] == "submitted_ftp"}
    assert submitted == {"ERR15996548"}
    assert {r["source"] for r in rows if r["run_accession"] != "ERR15996548"} == {"fastq_ftp"}
