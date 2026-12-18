"""Curation tests for MEZZELANI2021_OA_CBZ (PRJNA611904).

Mediterranean mussel digestive gland, control / pH 7.6 / carbamazepine
1 ug/L / both (Mezzelani et al. 2021, Environ Int 146:106269), five pools of
five mussels per group, single-end HiSeq 4000. Three comparisons were
prespecified before download: low pH vs control (primary), low pH on a
carbamazepine background, and carbamazepine vs control. After the run the
primary failed composition QC (testis RNA in two low-pH pools), so no
comparison pools.
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "MEZZELANI2021_OA_CBZ"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
PRIMARY = "lowph_vs_control_dg"
LEVELS = {
    PRIMARY: ("CTL", "PH"),
    "lowph_under_cbz_dg": ("CBZ", "CBZ_plusPH"),
    "cbz_vs_control_dg": ("CTL", "CBZ"),
}
STRESSOR = {
    PRIMARY: "ocean_acidification",
    "lowph_under_cbz_dg": "ocean_acidification",
    "cbz_vs_control_dg": "pollutant_exposure",
}
TREATMENT = {"CTL": "CTL", "PH": "ACD", "CBZ": "CBZ", "CBZ_plusPH": "CBZ+ACD"}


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


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_decoded_from_the_sample_aliases(samplesheet, ena_provenance):
    assert ena_provenance["bioproject"] == "PRJNA611904"
    assert len(samplesheet) == ena_provenance["n_runs"] == ena_provenance["n_samples"] == 20
    assert {r["library_layout"] for r in samplesheet} == {"SINGLE"}
    for row in samplesheet:
        m = re.fullmatch(r"(CTL|PH|CBZ|CBZ_plusPH)_([0-9]+)", row["sample_alias"])
        assert m, row["sample_alias"]
        assert row["condition"] == m.group(1)
        assert row["treatment"] == TREATMENT[m.group(1)]


def test_five_pools_of_five_per_group(samplesheet):
    assert Counter(r["condition"] for r in samplesheet) == {
        "CTL": 5, "PH": 5, "CBZ": 5, "CBZ_plusPH": 5,
    }
    assert len({r["sample_accession"] for r in samplesheet}) == 20
    assert {r["isolate"] for r in samplesheet} == {"Pool from 5 animals"}
    for cond in TREATMENT:
        reps = {r["biological_replicate"] for r in samplesheet if r["condition"] == cond}
        assert reps == {f"Replicate{i}" for i in range(1, 6)}


def test_comparisons_are_prespecified_and_exposure_only(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == set(LEVELS)
    for cid, comp in comps.items():
        assert comp["tissue"] == "digestive_gland"
        assert comp["life_stage"] == "adult"
        assert comp["stressor_standardized"] == STRESSOR[cid]
        assert comp["resilience_classification"] == "exposure_only"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["sample_size"] == 10 and comp["biological_replicates"] == 5


def test_species_label_is_flagged_as_unverified(study):
    assert study["species"] == "Mytilus galloprovincialis"
    assert "species_assignment_unverified" in study["quality_flags"]


def test_exposure_and_tank_layout_come_from_the_paper(study):
    for comp in study["comparisons"]:
        assert comp["exposure_duration"] == "28 days"
        if comp["stressor_standardized"] == "ocean_acidification":
            assert "pH 7.6" in comp["exposure_intensity"] and "pH 8.10" in comp["exposure_intensity"]
    assert "tank_level_replication" in study["quality_flags"]
    assert "effective n is 2" in " ".join(study["limitations"].split())
    assert study["accessions"]["doi"] == "10.1016/j.envint.2020.106269"


def test_config_runs_the_single_end_path_with_ph_vs_control_as_default():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'CTL'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'PH'", text, re.M)
    assert re.search(r"genome_assembly\s*=\s*'GCF_965363235.1'", text)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)


# --- post-run checks ---------------------------------------------------------

EXPECTED_DE = {  # comparison: (significant at padj < 0.05, of those up)
    PRIMARY: (224, 176),
    "lowph_under_cbz_dg": (31, 22),
    "cbz_vs_control_dg": (24, 5),
}


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


@pytest.mark.parametrize("cid", sorted(LEVELS))
def test_manifest_matches_the_prespecified_contrast(cid):
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").read_text())
    params = manifest["parameters"]
    control, treatment = LEVELS[cid]
    assert params["single_end"] is True and params["tag_seq"] is False
    assert params["control_levels"] == [control] and params["treatment_levels"] == [treatment]
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 10
    assert manifest["deseq2_design"]["residual_df"] == 8
    assert manifest["warnings"] == []


@pytest.mark.parametrize("cid", sorted(LEVELS))
def test_de_counts_are_pinned(cid):
    rows = _tsv(f"{STUDY_ID}_{cid}_dge_standardized.tsv")
    hits = [r for r in rows if r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05]
    assert (len(hits), sum(float(r["log2FoldChange"]) > 0 for r in hits)) == EXPECTED_DE[cid]


def test_harmonized_but_nothing_pools(study):
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"
    for comp in study["comparisons"]:
        assert (REPO_ROOT / comp["results_file"]).is_file()
        assert comp["meta_analysis_primary"] is False
        assert "testis" in comp["exclude_from_meta_analysis"]["reason"]


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    expected = {r["run_accession"]: r["read_count"] for r in samplesheet}
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert len(rows) == 20 and {r["run_accession"] for r in rows} == set(expected)
    for row in rows:
        assert row["read_count_observed"] == row["read_count_expected"] == expected[row["run_accession"]]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_two_low_ph_pools_carry_the_most_testis_rna():
    rows = {r["sample_id"]: r for r in _tsv("library_composition_qc.tsv")}
    assert len(rows) == 20
    for column in ("m_share_of_typed_mt_pct", "testis_panel_log2"):
        ranked = sorted(rows, key=lambda s: float(rows[s][column]), reverse=True)
        cutoff = min(float(rows[s][column]) for s in ("PH_192", "PH_195"))
        assert all(float(rows[s][column]) <= cutoff for s in ranked if s not in ("PH_192", "PH_195"))


def test_primary_result_depends_on_those_two_pools():
    rows = [r for r in _tsv("leave_one_out_qc.tsv") if r["comparison_id"] == PRIMARY]
    n_de = {r["dropped"]: int(r["n_de"]) for r in rows}
    assert len(n_de) == 10
    assert n_de["PH_195"] == 13 and n_de["PH_192"] == 41
    assert min(v for s, v in n_de.items() if s not in ("PH_192", "PH_195")) > 100


def test_replicate_dispersion_passes_and_is_highest_at_low_ph():
    rows = {r["condition"]: r for r in _tsv("replicate_dispersion_qc.tsv")}
    assert set(rows) == set(TREATMENT) and all(r["passes"] == "True" for r in rows.values())
    assert max(rows, key=lambda c: float(rows[c]["median_dispersion"])) == "PH"


def test_caveats_are_recorded(study):
    limitations = " ".join(study["limitations"].split())
    assert "Testis confound" in limitations and "Tank-level replication" in limitations
    for tag in ("DOWNLOAD", "REANALYSIS", "QC", "CURATOR DECISIONS", "HARMONIZED"):
        assert tag in study["provenance"]["curation_notes"]
