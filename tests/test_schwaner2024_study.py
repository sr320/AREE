"""Curation tests for SCHWANER2024_OA_VIBRIO.

Eastern oyster larvae, ocean acidification x Vibrio-cocktail challenge
(PRJNA909786; Schwaner et al. 2024, Fish Shellfish Immunol, larval Exp. 3).
It FAILED QC before harmonization: only 0.2-7.6% of fragments per library
map to the oyster transcriptome, and the rest is other organisms (spionid
polychaete, protists, bacteria). These tests pin the design decoded from ENA
and the decisions that are easy to erode later: the alias decoding, the
missing library, and above all that nothing from this study is harmonized
or pooled.
"""
from __future__ import annotations

import csv
import json
import re

import pytest
import yaml

from common import DATA_DIR, STUDIES_DIR

STUDY_ID = "SCHWANER2024_OA_VIBRIO"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID


def _tsv(name):
    with open(STUDY_DIR / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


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


def test_samplesheet_matches_live_ena_design_snapshot(samplesheet):
    prov = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert prov["bioproject"] == "PRJNA909786"
    assert prov["n_runs"] == prov["n_samples"] == len(samplesheet) == 23
    sizes = prov["group_sizes"]
    assert len(sizes) == 8
    # Library 22 (O6hrE2C) was never deposited; every other cell has 3.
    assert sizes.pop("h006_oa_nobac") == 2
    assert set(sizes.values()) == {3}
    assert "O6hrE2C" not in {r["sample_id"] for r in samplesheet}


def test_alias_decoding_agrees_with_experiment_titles():
    """A = ambient ('con'), E = OA, B = bacteria, C = none; checked against
    the deposited experiment title so a relabelled deposit is caught."""
    for row in _tsv("design.tsv"):
        alias, title = row["_alias"], row["deposited_title"]
        m = re.fullmatch(r"O(6hr|3d)([AE])([123])([BC])", alias)
        assert m, alias
        assert (row["ph"] == "oa") == ("OA" in title) == (m[2] == "E")
        assert (row["bacteria"] == "bac") == title.endswith("bac") == alias.endswith("B")
        assert (row["timepoint"] == "h006") == title.startswith("6 hr") == alias.startswith("O6hr")


def test_failed_qc_keeps_the_study_out_of_every_pool(study):
    assert study["qc_status"] == "failed"
    assert study["analysis_status"] != "harmonized"
    assert not any(c.get("meta_analysis_primary") for c in study["comparisons"])
    assert all(c["results_file"] is None for c in study["comparisons"])
    assert not list(STUDY_DIR.glob("*_dge_standardized.tsv"))


def test_archived_composition_qc_records_the_failure():
    rows = _tsv("library_composition_qc.tsv")
    assert len(rows) == 23
    mapped = [float(r["percent_mapped"]) for r in rows]
    assert max(mapped) < 10
    # The unmapped majority is not oyster mitochondrial transcription.
    assert sorted(float(r["pct_r1_cvirginica_mt"]) for r in rows)[len(rows) // 2] < 5
    # Spionid polychaete (Polydora cornuta 16S) is in nearly every library.
    assert sum(float(r["pct_r1_polydora_cornuta_16s"]) > 0 for r in rows) >= 20


def test_blast_sample_is_mostly_not_oyster():
    rows = _tsv("blast_read_sample.tsv")
    assert len(rows) == 71
    oyster = sum(r["category"] == "oyster" for r in rows)
    assert oyster < len(rows) / 4
    assert any(r["category"] == "spionid_polychaete" for r in rows)


def test_reanalysis_does_not_reproduce_the_paper_deg_counts():
    rows = {r["comparison_id"]: r for r in _tsv("de_summary_vs_paper.tsv")}
    assert len(rows) == 8
    assert all(int(r["padj_lt_0.05"]) <= 3 for r in rows.values())
    assert rows["oa_vs_ctrl_bac_3d"]["paper_table1_degs"] == "578 up, 159 down"
    assert rows["bac_vs_nobac_oa_3d"]["paper_table1_degs"] == "1179 up, 328 down"
