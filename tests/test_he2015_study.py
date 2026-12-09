"""Curation tests for HE2015_OSHV_TIMECOURSE.

Pacific oyster gill after injection of OsHV-1 uVar or seawater, sampled at
6, 12, 24, 48 and 120 h, three oysters per group, single-end GAII RNA-seq
(He et al. 2015, Fish Shellfish Immunol). These tests pin the deposited
design (33 runs in 11 BioSamples, one run deposited as WXS), the five
time-matched comparisons with 48 h primary, the NCBI download provenance,
that the committed runs are the registered ones (single-end full-length
path, 3 vs 3, viral QC on), and the curation findings: one oyster per
library, clean controls, uneven infection after 24 h, and six oysters with a
C. angulata-type mitogenome.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR

STUDY_ID = "HE2015_OSHV_TIMECOURSE"
STUDY_PATH = STUDIES_DIR / f"{STUDY_ID}.yaml"
STUDY_DIR = DATA_DIR / "studies" / STUDY_ID
CONFIG_PATH = REPO_ROOT / "config" / f"{STUDY_ID}.config"
HOURS = (6, 12, 24, 48, 120)
PRIMARY = "oshv1_vs_seawater_48h_gill"


@pytest.fixture(scope="module")
def study():
    return yaml.safe_load(STUDY_PATH.read_text())


@pytest.fixture(scope="module")
def samplesheet():
    with open(STUDY_DIR / "samplesheet.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _tsv(name):
    with open(STUDY_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def test_study_validates():
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_design_is_33_runs_in_11_biosamples(samplesheet):
    provenance = json.loads((STUDY_DIR / "ena_provenance.json").read_text())
    assert provenance["bioproject"] == "PRJNA282703"
    assert len(samplesheet) == provenance["n_runs"] == 33
    assert len({r["sample_accession"] for r in samplesheet}) == provenance["n_samples"] == 11
    assert {r["library_layout"] for r in samplesheet} == {"SINGLE"}
    levels = {"Time0"} | {f"{h}h_{arm}" for h in HOURS for arm in ("control", "OsHV_1")}
    assert Counter(r["condition"] for r in samplesheet) == dict.fromkeys(levels, 3)
    for row in samplesheet:
        # Control labels only in control BioSamples, injected only in OsHV-1 ones.
        if "inj" in row["sample_id"]:
            assert row["condition"].endswith("OsHV_1")
        elif "SW" in row["sample_id"] or "control" in row["sample_id"]:
            assert row["condition"].endswith("control")
    # The run deposited as WXS is kept as the third 12 h control.
    wxs = [r for r in samplesheet if r["run_accession"] == "SRR2002939"]
    assert wxs and wxs[0]["condition"] == "12h_control"


def test_five_time_matched_comparisons_48h_primary(study):
    comps = {c["comparison_id"]: c for c in study["comparisons"]}
    assert set(comps) == {f"oshv1_vs_seawater_{h}h_gill" for h in HOURS}
    for cid, comp in comps.items():
        assert comp["meta_analysis_primary"] is (cid == PRIMARY)
        assert comp["tissue"] == "gill"
        assert comp["stressor_standardized"] == "pathogen_challenge"
        assert comp["phenotype"] == "disease_susceptibility"
        assert comp["resilience_classification"] == "disease"
        assert comp["contrast_type"] == "exposure_response"
        assert comp["sample_size"] == 6 and comp["biological_replicates"] == 3
        assert (REPO_ROOT / comp["results_file"]).exists()
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"


@pytest.mark.parametrize("hours", HOURS)
def test_the_committed_run_is_the_one_registered(hours):
    """Single-end full-length path, time-matched control, 3 vs 3, viral QC on."""
    cid = f"oshv1_vs_seawater_{hours}h_gill"
    manifest = json.loads((STUDY_DIR / f"{STUDY_ID}_{cid}_workflow_manifest.json").read_text())
    assert manifest["parameters"]["tag_seq"] is False
    assert manifest["parameters"]["single_end"] is True
    assert manifest["parameters"]["control_levels"] == [f"{hours}h_control"]
    assert manifest["parameters"]["treatment_levels"] == [f"{hours}h_OsHV_1"]
    assert manifest["deseq2_design"]["design"] == "~condition"
    assert manifest["deseq2_design"]["n_libraries_or_units"] == 6
    assert manifest["deseq2_design"]["residual_df"] == 4
    assert all(f.get("matches_bundle_provenance", True) for f in manifest["reference"]["files"])
    # The only warnings are injected oysters below the viral detection threshold.
    viral = _tsv(f"{STUDY_ID}_{cid}_viral_load.tsv")
    undetected = {r["sample_id"] for r in viral if r["condition"].endswith("OsHV_1") and r["virus_detected"] == "False"}
    assert all(w.startswith("no_viral_reads_in_challenged_sample: ") for w in manifest["warnings"])
    assert {w.split(": ")[1].split(" ")[0] for w in manifest["warnings"]} == undetected


def test_every_fastq_was_read_count_verified_from_ncbi(samplesheet):
    rows = _tsv("fastq_ncbi_provenance.tsv")
    assert {(r["run_accession"], r["mate"]) for r in rows} == {
        (r["run_accession"], "0") for r in samplesheet
    }
    for row in rows:
        assert row["source"] == "NCBI SRA"
        assert row["read_count_observed"] == row["read_count_expected"]
        assert re.fullmatch(r"[0-9a-f]{64}", row["sha256"])


def test_replicate_dispersion_qc_passes():
    rows = _tsv("replicate_dispersion_qc.tsv")
    assert len(rows) == 10
    assert all(r["passes"] == "True" for r in rows)


def test_every_library_is_one_oyster(samplesheet):
    rows = _tsv("library_composition_qc.tsv")
    assert {r["run_accession"] for r in rows} == {r["run_accession"] for r in samplesheet}
    for row in rows:
        assert int(row["mt_sites_intermediate"]) <= 3
    mt = {r["sample_id"]: r["mt_type"] for r in rows}
    assert {s for s, t in mt.items() if t == "angulata"} == {
        "Time0_2", "12h_inj3", "24h_SW1", "48h_inj2", "120h_SW1", "120h_SW3"
    }


def test_viral_qc_controls_clean_and_infection_uneven():
    detected = {}
    for hours in HOURS:
        for row in _tsv(f"{STUDY_ID}_oshv1_vs_seawater_{hours}h_gill_viral_load.tsv"):
            assert row["excluded_from_de"] == "False"
            if row["condition"].endswith("control"):
                assert float(row["viral_per_million"]) < 10
            else:
                detected.setdefault(hours, []).append(row["virus_detected"] == "True")
    assert [sum(detected[h]) for h in HOURS] == [0, 3, 3, 1, 0]


def test_caveats_are_recorded(study):
    assert {"low_replication", "ambiguous_phenotype_definition", "species_assignment_unverified"} <= set(
        study["quality_flags"]
    )
    limitations = " ".join(study["limitations"].split())
    for text in ("Replicates share BioSamples", "One control run mislabelled", "Methods not read",
                 "Uneven infection", "Mitochondrial introgression"):
        assert text in limitations
    notes = study["provenance"]["curation_notes"]
    for tag in ("LABEL CHECK", "DOWNLOAD", "REANALYSIS", "QC", "HARMONIZED"):
        assert tag in notes


def test_config_runs_single_end_with_viral_qc():
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert not re.search(r"^\s*tag_seq\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*single_end\s*=\s*true\b", text, re.M)
    assert re.search(r"^\s*control_level\s*=\s*'48h_control'", text, re.M)
    assert re.search(r"^\s*treatment_level\s*=\s*'48h_OsHV_1'", text, re.M)
    assert re.search(r"^\s*viral_reference\s*=\s*'data/reference/pathogens/OsHV-1/NC_005881.2.fasta'", text, re.M)
    block = re.search(r"rnaseq \{(.*?)\}", text, re.S).group(1)
    assert re.search(r"comparison_id\s*=\s*null", block)
