"""Tests for CALLA2026_OSHV — AREE's first registered raw_reanalysis study.

Nothing has been harmonized from this study yet; the reanalysis has not been
run. What these tests protect is the curation: that the registered design still
matches the design deposited in ENA, and that the study is not quietly
over-claimed as resilience evidence it does not contain.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest
import yaml

from common import DATA_DIR, REPO_ROOT, STUDIES_DIR, load_vocab

STUDY_PATH = STUDIES_DIR / "CALLA2026_OSHV.yaml"
STUDY_DIR = DATA_DIR / "studies" / "CALLA2026_OSHV"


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


# --------------------------------------------------------------------------- #
# The registered design must match the deposited design
# --------------------------------------------------------------------------- #


def test_study_validates(study):
    from intake.schema_validate import validate_study_file

    result = validate_study_file(STUDY_PATH)
    assert result.valid, result.errors


def test_samplesheet_matches_the_deposited_run_count(samplesheet, ena_provenance):
    assert len(samplesheet) == 42
    assert ena_provenance["n_runs"] == 42
    assert ena_provenance["bioproject"] == "PRJNA1329250"


def test_design_is_two_populations_by_four_viral_strains(samplesheet):
    breeds = {r["breed"] for r in samplesheet}
    strains = {r["viral_strain"] for r in samplesheet}
    assert breeds == {"Midori", "Myagi"}
    assert strains == {"Control", "Australia", "France", "USA"}


def test_every_group_is_replicated_enough_for_differential_expression(ena_provenance):
    """The screen that PRJNA623063 failed. n>=3 per group, or DESeq2 is meaningless."""
    assert ena_provenance["min_group_size"] >= 3
    assert len(ena_provenance["group_sizes"]) == 8


def test_each_comparison_matches_its_group_sizes(study, ena_provenance):
    """sample_size and biological_replicates must come from the deposited data."""
    groups = ena_provenance["group_sizes"]
    for comp in study["comparisons"]:
        population = "Midori" if comp["comparison_id"].startswith("midori") else "Myagi"
        strain = {"australia": "Australia", "france": "France", "usa": "USA"}[
            comp["comparison_id"].split("_")[2]
        ]
        treated = groups[f"{population}_{strain}"]
        control = groups[f"{population}_Control"]
        excluded = len(comp.get("excluded_samples") or [])
        assert comp["biological_replicates"] == treated, comp["comparison_id"]
        assert comp["sample_size"] == treated + control - excluded, comp["comparison_id"]


def test_all_six_comparisons_are_registered(study):
    ids = {c["comparison_id"] for c in study["comparisons"]}
    assert len(ids) == 6
    assert all(("midori" in i) or ("miyagi" in i) for i in ids)


def test_fastq_manifest_covers_every_run_as_paired_end(samplesheet):
    with open(STUDY_DIR / "fastq_manifest.tsv") as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    runs_in_sheet = {r["run_accession"] for r in samplesheet}
    runs_in_manifest = {r["run_accession"] for r in manifest}
    assert runs_in_sheet == runs_in_manifest
    # Paired-end: two files per run, each with an ENA-supplied checksum.
    assert len(manifest) == 2 * len(runs_in_sheet)
    assert all(len(r["md5"]) == 32 for r in manifest)


# --------------------------------------------------------------------------- #
# The study must not be over-claimed
# --------------------------------------------------------------------------- #


def test_not_claimed_as_resilience_evidence(study):
    """The BioProject title says "tolerance", but no survival phenotype was
    measured for these animals. Registering this as disease_resistance would
    assert a resilience outcome the data does not contain."""
    for comp in study["comparisons"]:
        assert comp["phenotype"] == "disease_susceptibility", comp["comparison_id"]
        assert comp["resilience_classification"] == "disease", comp["comparison_id"]
        assert comp["phenotype_unit"] is None, (
            f"{comp['comparison_id']} claims a phenotype unit, but no phenotype "
            "was measured for these animals"
        )


def test_phenotype_classification_matches_the_ontology_default(study):
    """A mismatch would be a curator override needing written justification."""
    vocab = load_vocab("phenotype_ontology")
    for comp in study["comparisons"]:
        expected = vocab[comp["phenotype"]]["resilience_relevance"]
        assert comp["resilience_classification"] == expected


def test_unknown_exposure_parameters_are_null_not_invented(study):
    """Dose, duration, and timing are absent from the deposited metadata and the
    paper is paywalled. They must stay empty rather than be filled with a guess."""
    for comp in study["comparisons"]:
        assert comp["exposure_intensity"] is None
        assert comp["exposure_duration"] is None
        assert comp["exposure_timing"] is None


def test_all_comparisons_run_at_full_depth_and_harmonized(study):
    """All six comparisons have full-depth results; viral QC leaves warnings."""
    assert study["analysis_status"] == "harmonized"
    assert study["qc_status"] == "passed_with_warnings"
    for comp in study["comparisons"]:
        cid = comp["comparison_id"]
        assert comp["results_file"] == (
            f"data/studies/CALLA2026_OSHV/CALLA2026_OSHV_{cid}_dge_standardized.tsv"
        )
        assert (REPO_ROOT / comp["results_file"]).exists()
        assert (STUDY_DIR / f"CALLA2026_OSHV_{cid}_workflow_manifest.json").exists()


def test_uninfected_challenged_animals_are_kept():
    """Virus-negative challenged animals stay in; only the infected control goes."""
    kept_negative = {
        "midori_oshv1_usa_vs_control": {"DO_SD_3", "DO_SD_4"},
        "miyagi_oshv1_france_vs_control": {"YA_FR_1", "YA_FR_3"},
    }
    for cid, negatives in kept_negative.items():
        with open(STUDY_DIR / f"CALLA2026_OSHV_{cid}_viral_load.tsv") as fh:
            rows = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        for sid in negatives:
            assert rows[sid]["virus_detected"] == "False"
            assert rows[sid]["excluded_from_de"] == "False"
    with open(STUDY_DIR / "CALLA2026_OSHV_midori_oshv1_usa_vs_control_viral_load.tsv") as fh:
        rows = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert rows["DO_CT_4"]["excluded_from_de"] == "True"


def test_ambiguous_phenotype_is_flagged(study):
    assert "ambiguous_phenotype_definition" in study["quality_flags"]


def test_reanalysis_target_is_the_crosswalk_annotation(study):
    """Reanalyzing against the annotation the crosswalk is built from is what
    spares this study the assembly crossing HESSER2024_VCOR carries."""
    from common import resolve_assembly

    assembly = resolve_assembly(study["genome_assembly"])
    assert assembly["assembly_id"] == "xbMagGiga1.1"
    assert assembly["is_ncbi_reference"] is True
    assert study["annotation_version"] == assembly["annotation_release"]


# --------------------------------------------------------------------------- #
# The BioProject cross-check
# --------------------------------------------------------------------------- #


def test_bioproject_mismatch_is_caught(tmp_path, monkeypatch):
    """A study YAML must not drift away from the data its sample sheet came from."""
    import intake.schema_validate as sv

    doc = yaml.safe_load(STUDY_PATH.read_text())
    doc["accessions"]["bioproject"] = "PRJNA9999999"
    path = tmp_path / "CALLA2026_OSHV.yaml"
    path.write_text(yaml.safe_dump(doc))
    monkeypatch.setattr(sv, "DATA_DIR", DATA_DIR)

    result = sv.validate_study_file(path)
    assert not result.valid
    assert any("PRJNA9999999" in e for e in result.errors)


def test_only_miyagi_usa_is_prespecified_for_pooling(study):
    """Two comparisons from one study cannot both enter a pool; the prespecified
    one is Miyagi USA, the comparison already pooled with DELISLE2020_OSHV_TEMP."""
    primary = [c["comparison_id"] for c in study["comparisons"] if c.get("meta_analysis_primary")]
    assert primary == ["miyagi_oshv1_usa_vs_control"]




def test_do_ct_4_is_excluded_from_every_midori_comparison_and_nothing_else(study):
    """DO_CT_4 is an unchallenged Midori control that carries OsHV-1, so every
    contrast against the Midori controls must drop it; Miyagi contrasts do not
    use it and must exclude nothing."""
    for comp in study["comparisons"]:
        excluded = [e["sample_id"] for e in comp.get("excluded_samples") or []]
        if comp["comparison_id"].startswith("midori"):
            assert excluded == ["DO_CT_4"], comp["comparison_id"]
        else:
            assert excluded == [], comp["comparison_id"]


def test_committed_manifests_agree_with_registered_exclusions(study):
    """A result file must have been produced with exactly the exclusions the
    registry declares for it, so the registry cannot claim an exclusion the
    data do not reflect (or the reverse)."""
    for comp in study["comparisons"]:
        if not comp["results_file"]:
            continue
        manifest = STUDY_DIR / Path(comp["results_file"]).name.replace(
            "_dge_standardized.tsv", "_workflow_manifest.json")
        params = json.loads(manifest.read_text())["parameters"]
        declared = sorted(e["sample_id"] for e in comp.get("excluded_samples") or [])
        assert sorted(params.get("exclude_samples", [])) == declared, comp["comparison_id"]


def test_do_ct_4_viral_load_is_recorded_with_the_result_it_justifies():
    """The exclusion's evidence is a committed file, not a claim."""
    path = STUDY_DIR / "CALLA2026_OSHV_midori_oshv1_australia_vs_control_viral_load.tsv"
    with open(path) as fh:
        viral = list(csv.DictReader(fh, delimiter="\t"))
    by_id = {r["sample_id"]: r for r in viral}
    assert by_id["DO_CT_4"]["virus_detected"] == "True"
    assert by_id["DO_CT_4"]["excluded_from_de"] == "True"
    controls = [r for r in viral if r["condition"] == "Midori_Control" and r["sample_id"] != "DO_CT_4"]
    assert len(controls) == 5 and all(r["virus_detected"] == "False" for r in controls)
    challenged = [r for r in viral if r["condition"] == "Midori_Australia"]
    assert len(challenged) == 5 and all(r["virus_detected"] == "True" for r in challenged)


def test_excluded_samples_are_real_midori_controls(study, samplesheet):
    rows = {r["sample_id"]: r for r in samplesheet}
    for comp in study["comparisons"]:
        for entry in comp.get("excluded_samples") or []:
            assert rows[entry["sample_id"]]["condition"] == "Midori_Control"
            assert entry["reason"] and entry["evidence"]


def test_only_two_midori_france_animals_carry_the_virus():
    """The near-null France contrast is explained by infection, not by the
    pipeline: 2 of 5 challenged animals are virus-positive. All five stay in
    the comparison; see the study limitations."""
    path = STUDY_DIR / "CALLA2026_OSHV_midori_oshv1_france_vs_control_viral_load.tsv"
    with open(path) as fh:
        viral = list(csv.DictReader(fh, delimiter="\t"))
    challenged = {r["sample_id"]: r for r in viral if r["condition"] == "Midori_France"}
    infected = sorted(s for s, r in challenged.items() if r["virus_detected"] == "True")
    assert len(challenged) == 5
    assert infected == ["DO_FR_2", "DO_FR_3"]
    assert not any(r["excluded_from_de"] == "True" for r in challenged.values())
