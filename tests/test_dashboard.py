"""The dashboard builder must summarize whatever the pipeline has produced, keep
real and simulated evidence apart, and say plainly when outputs are missing."""
import json

import pandas as pd
import pytest
from click.testing import CliRunner
from conftest import ALL_DEMO_STUDY_IDS

import reporting.dashboard as dashboard
from aree.cli import main
from reporting.dashboard import build_dashboard_data

REQUIRED_TOP_LEVEL = {
    "generated_at", "repo_url", "commit", "artifacts_present", "kpis", "studies",
    "comparisons", "evidence", "candidates", "pools", "activity", "tests",
    "implementation_status", "vocab",
}


def dashboard_tier_order():
    from prioritize.rank import TIER_ORDER
    return TIER_ORDER


def _point_at_reports(monkeypatch, reports_dir):
    monkeypatch.setattr(dashboard, "EVIDENCE_TABLE", reports_dir / "evidence" / "evidence_table.tsv")
    monkeypatch.setattr(dashboard, "CANDIDATES_TABLE", reports_dir / "evidence_cards" / "candidates.tsv")
    monkeypatch.setattr(dashboard, "META_ANALYSIS_DIR", reports_dir / "meta_analysis")
    monkeypatch.setattr(dashboard, "MANIFESTS_DIR", reports_dir / "manifests")
    monkeypatch.setattr(dashboard, "TOP_CANDIDATES_MD", reports_dir / "top_candidates_summary.md")


def test_builder_reports_missing_outputs_instead_of_failing(tmp_path, monkeypatch):
    _point_at_reports(monkeypatch, tmp_path / "empty_reports")
    out = tmp_path / "site" / "dashboard" / "data.json"

    data = build_dashboard_data(out)

    assert out.exists()
    assert set(data) >= REQUIRED_TOP_LEVEL
    present = data["artifacts_present"]
    assert present["evidence_table"] is False
    assert present["candidates"] is False
    # Registry-derived counts still come through; pipeline-derived counts are zero.
    # The simulated demo studies are fixtures, left out unless asked for.
    assert data["includes_simulated"] is False
    assert data["kpis"]["n_studies_simulated"] == 0
    assert data["kpis"]["n_studies_real"] >= 1
    assert data["kpis"]["n_evidence_records_real"] == 0
    assert data["candidates"]["top_real"] == []
    assert data["candidates"]["top_real_by_phenotype"] == {}
    assert all(not c["harmonized"] for c in data["comparisons"])
    # Nothing fabricated: no cards were copied when there were none to copy.
    assert not (out.parent / "cards").exists()

    with_demo = build_dashboard_data(out, include_simulated=True)
    assert with_demo["includes_simulated"] is True
    assert with_demo["kpis"]["n_studies_simulated"] >= 6
    assert with_demo["kpis"]["n_studies_real"] == data["kpis"]["n_studies_real"]


def test_builder_summarizes_a_demo_pipeline_run(isolated_reports, isolated_registry, tmp_path, monkeypatch):
    runner = CliRunner()
    for study_id in ALL_DEMO_STUDY_IDS:
        assert runner.invoke(main, ["register-study", f"registry/demo_studies/{study_id}.yaml"]).exit_code == 0
        assert runner.invoke(main, ["harmonize", "--study", study_id, "--date", "2026-01-01"]).exit_code == 0
    assert runner.invoke(main, ["meta-analyze", "--feature-type", "gene"]).exit_code == 0
    assert runner.invoke(main, ["build-evidence-cards"]).exit_code == 0

    reports_dir = isolated_reports["evidence_table_path"].parent.parent
    _point_at_reports(monkeypatch, reports_dir)
    out = tmp_path / "site" / "dashboard" / "data.json"

    data = build_dashboard_data(out, include_simulated=True)

    assert data["artifacts_present"]["evidence_table"] is True
    assert data["artifacts_present"]["candidates"] is True
    kpis = data["kpis"]
    assert kpis["n_evidence_records_simulated"] > 0
    # The demo run harmonized no real study, so real evidence must read as zero,
    # not be inflated by the simulated records.
    assert kpis["n_evidence_records_real"] == 0
    assert kpis["n_candidates_real_high_priority"] == 0
    assert all(r["simulated"] for r in data["candidates"]["top_simulated"])
    assert data["candidates"]["top_real"] == []
    assert data["candidates"]["top_real_by_phenotype"] == {}

    # Each phenotype gets its own short list, so a pool that never reaches the
    # overall top list still shows its best candidates, in ranked order.
    by_phen = data["candidates"]["top_simulated_by_phenotype"]
    assert {"thermal_tolerance", "larval_viability"} <= set(by_phen)
    tier_rank = {t: i for i, t in enumerate(dashboard_tier_order())}
    for phen, rows in by_phen.items():
        assert 0 < len(rows) <= dashboard.TOP_N_PER_PHENOTYPE
        assert all(r["phenotype"] == phen and r["simulated"] for r in rows)
        # Unpooled candidates carry no score and sort after every scored one.
        keys = [(tier_rank[r["tier"]], r["score"] is None, -(r["score"] or 0)) for r in rows]
        assert keys == sorted(keys)

    by_study = {r["study_id"]: r for r in data["evidence"]["by_study"]}
    assert set(ALL_DEMO_STUDY_IDS) <= set(by_study)
    assert all(by_study[s]["simulated"] for s in ALL_DEMO_STUDY_IDS)

    # Every demo comparison is marked harmonized and its record count matches.
    demo_comparisons = [c for c in data["comparisons"] if c["simulated"]]
    assert demo_comparisons and all(c["harmonized"] for c in demo_comparisons)
    assert sum(c["n_evidence_records"] for c in demo_comparisons) == kpis["n_evidence_records_simulated"]

    # The Pages workflow only runs `meta-analyze --feature-type gene`, which
    # writes the all-phenotypes file, so pools must be read from it too.
    meta_files = sorted(p.name for p in (reports_dir / "meta_analysis").glob("*_meta_analysis.tsv"))
    assert meta_files == ["all_phenotypes_gene_meta_analysis.tsv"]
    assert data["pools"], "no pools summarized from the all-phenotypes meta-analysis file"
    assert all(p["simulated"] for p in data["pools"])
    assert {p["phenotype"] for p in data["pools"]} >= {"thermal_tolerance", "larval_viability"}
    assert kpis["n_real_pools_k2plus"] == 0

    # Cards for the top simulated candidates were copied beside the JSON with
    # Quarto front matter, and the JSON links to them by a path relative to the
    # home page, which sits one directory above data.json.
    linked = [r["card_page"] for r in data["candidates"]["top_simulated"] if r["card_page"]]
    assert linked
    for page in linked:
        assert page.startswith(f"{out.parent.name}/cards/")
        card = out.parent.parent / page.replace(".html", ".md")
        assert card.exists()
        text = card.read_text()
        assert text.startswith("---\ntitle:")
        assert "\nsidebar: false\n" in text.split("\n---\n", 1)[0]

    # The JSON round-trips (no NaN, no numpy scalars).
    reloaded = json.loads(out.read_text())
    assert reloaded["kpis"] == kpis


def test_cli_build_dashboard_writes_json(tmp_path, monkeypatch):
    _point_at_reports(monkeypatch, tmp_path / "empty_reports")
    out = tmp_path / "data.json"
    result = CliRunner().invoke(main, ["build-dashboard", "--out", str(out)])
    assert result.exit_code == 0, result.output
    assert "Pipeline outputs not found" in result.output
    assert json.loads(out.read_text())["kpis"]["n_studies_simulated"] == 0
    result = CliRunner().invoke(main, ["build-dashboard", "--out", str(out), "--include-simulated"])
    assert result.exit_code == 0, result.output
    assert json.loads(out.read_text())["kpis"]["n_studies_simulated"] >= 6


@pytest.mark.parametrize("citation,expected", [
    ("Calla B, Thompson NF, Burge CA (2026). Population-specific ...", "Calla B, Thompson NF, Burge CA (2026)"),
    ("Valdivieso A, Duperret L, Petton B, Courtay G, Romatif O, Pouzadoux J, Henry S, Smith B (2025). Title",
     "Valdivieso A et al. (2025)"),
    ("A very long citation without a parenthesized year that exceeds eighty characters and should break cleanly on a word boundary",
     "A very long citation without a parenthesized year that exceeds eighty…"),
    ("", ""),
    (None, ""),
])
def test_short_citation(citation, expected):
    assert dashboard._short_citation(citation) == expected


def _candidate_row(feature, contrast, adj_p, k=1, predictive=None, score=50.0):
    return {
        "feature_id_standardized": feature, "feature_type": "gene", "phenotype": "thermal_tolerance",
        "tier": "emerging", "evidence_class": "resilience_associated", "context_replication": "single_study",
        "contrast_type": contrast, "is_predictive_baseline": contrast == "baseline_phenotype_difference"
        if predictive is None else predictive,
        "score": score, "pooling_status": "pooled", "k_studies": k, "studies": "BASE_STUDY",
        "total_sample_size": 11, "pooled_effect": -1.5, "adjusted_p_value": adj_p,
        "direction_consistency": 1.0, "i_squared": 0.0, "n_supporting_layers": 1, "mapping_confidences": "exact",
        "simulated": False, "species_taxid": 29159, "orthogroup_id": "", "card_file": "",
    }


def test_predictive_baseline_section_lists_significant_baseline_candidates(tmp_path, monkeypatch):
    import pandas as pd

    rows = [
        _candidate_row("111", "baseline_phenotype_difference", 1e-6, score=55.0),
        _candidate_row("222", "baseline_phenotype_difference", 0.3, score=60.0),  # not significant
        _candidate_row("333", "exposure_response", 1e-9, score=70.0),  # a response, not a baseline
        # A missing flag must read as False, not as bool(nan).
        _candidate_row("444", "baseline_phenotype_difference", 1e-6, predictive=float("nan")),
    ]
    table = tmp_path / "candidates.tsv"
    pd.DataFrame(rows).to_csv(table, sep="\t", index=False)
    monkeypatch.setattr(dashboard, "CANDIDATES_TABLE", table)

    pb = dashboard._candidate_summary({"thermal_tolerance": "Thermal tolerance"})["predictive_baseline"]
    assert pb["n"] == 2 and pb["n_significant"] == 1 and pb["n_significant_replicated"] == 0
    assert [r["feature_id_standardized"] for r in pb["top"]] == ["111"]
    assert pb["top"][0]["is_predictive_baseline"] is True
    assert pb["top"][0]["contrast_type"] == "baseline_phenotype_difference"
    assert pb["studies"] == ["BASE_STUDY"] and pb["phenotypes"] == ["thermal_tolerance"]
    assert pb["studies_significant"] == ["BASE_STUDY"]
    json.dumps(pb)  # serializable as data.json


def test_predictive_baseline_null_study_is_not_named_as_a_significant_source(tmp_path, monkeypatch):
    import pandas as pd

    sig = _candidate_row("111", "baseline_phenotype_difference", 1e-6)
    null = {**_candidate_row("222", "baseline_phenotype_difference", 0.96), "studies": "NULL_STUDY"}
    pooled = {**_candidate_row("333", "baseline_phenotype_difference", 0.01, k=2),
              "studies": "BASE_STUDY|OTHER_STUDY"}
    table = tmp_path / "candidates.tsv"
    pd.DataFrame([sig, null, pooled]).to_csv(table, sep="\t", index=False)
    monkeypatch.setattr(dashboard, "CANDIDATES_TABLE", table)

    pb = dashboard._candidate_summary({"thermal_tolerance": "Thermal tolerance"})["predictive_baseline"]
    assert pb["studies"] == ["BASE_STUDY", "NULL_STUDY", "OTHER_STUDY"]
    assert pb["studies_significant"] == ["BASE_STUDY", "OTHER_STUDY"]
    assert pb["n_significant"] == 2 and pb["n_significant_replicated"] == 1


def test_predictive_baseline_section_is_present_when_there_is_none(tmp_path, monkeypatch):
    _point_at_reports(monkeypatch, tmp_path / "empty_reports")
    data = build_dashboard_data(tmp_path / "data.json")
    assert data["candidates"]["predictive_baseline"] == {
        "n": 0, "n_significant": 0, "n_significant_replicated": 0, "studies": [],
        "studies_significant": [], "phenotypes": [], "top": []}


def test_load_evidence_keeps_numeric_gene_ids_as_strings_without_dot_zero(tmp_path, monkeypatch):
    ev_path = tmp_path / "evidence_table.tsv"
    pd.DataFrame([
        {"study_id": "S1", "simulated": False, "species_taxid": 29159, "feature_id_standardized": "111134846",
         "feature_id_original": "111134846", "orthogroup_id": "OG1", "phenotype": "thermal_tolerance",
         "adjusted_p_value": 0.01},
        {"study_id": "S1", "simulated": False, "species_taxid": 29159, "feature_id_standardized": float("nan"),
         "feature_id_original": "UNRES1", "orthogroup_id": float("nan"), "phenotype": "thermal_tolerance",
         "adjusted_p_value": 0.5},
    ]).to_csv(ev_path, sep="\t", index=False)
    monkeypatch.setattr(dashboard, "EVIDENCE_TABLE", ev_path)
    ev = dashboard._load_evidence()
    row = {"feature_id_standardized": "105333935", "species_taxid": 129788, "orthogroup_id": "OG1", "simulated": False}
    dashboard._attach_ortholog_lookup([row], ev)
    assert row["orthologs"][0]["genes"] == ["111134846"]


def test_gff_route_crosswalk_populates_gene_annotations(tmp_path, monkeypatch):
    cw = tmp_path / "mgall_gene_id_crosswalk.tsv"
    pd.DataFrame([
        {"gene_id": "MGAL_101", "ncbi_gene_id": "", "gene_symbol": "hsp70", "gene_description": "Heat shock protein 70",
         "gene_type": "protein_coding"},
    ]).to_csv(cw, sep="\t", index=False)
    monkeypatch.setattr(dashboard, "_built_crosswalks", lambda: [cw])
    frame = dashboard.gene_annotation_frame()
    assert frame.loc[0, "feature_id"] == "MGAL_101"
    ann = dashboard._gene_annotations(["MGAL_101"])
    assert ann["MGAL_101"]["gene_symbol"] == "hsp70"
    assert ann["MGAL_101"]["gene_description"] == "Heat shock protein 70"


def test_publish_card_adds_nav_and_humanizes_tokens(tmp_path):
    raw = tmp_path / "src_card.md"
    raw.write_text(
        "# Evidence card: 105318598 — Toxicant tolerance\n\n"
        "**Tier:** `high_priority_cross_study`  **Score:** 54.67 / 100\n"
        "**Evidence class:** `stress_response`  **Contrast type:** `exposure_response`\n\n"
        "Stressor(s) behind the pooled estimate: `harmful_algal_bloom|pollutant_exposure`.\n"
        "- Ortholog context: orthogroup `OG1` is on its own card under "
        "`evidence_cards/cross_species/` (`aree build-cross-species-cards`).\n"
        "- Independent studies supporting: 2 (STUDY_A|STUDY_B)\n"
        "- Quality flags present across contributing evidence: low_replication|raw_data_available\n\n"
        "Other molecular layers:\n"
        "| study | layer |\n"
        "|---|---|\n"
        "| S1 | methylation |\n"
    )
    cards_dir = tmp_path / "dashboard" / "cards"
    page = dashboard._publish_card(raw, cards_dir)
    assert page == "dashboard/cards/src_card.html"
    published = (cards_dir / "src_card.md").read_text()
    assert "\nsidebar: false\n" in published
    assert "\ncode-copy: false\n" in published
    assert "\npage-layout: full\n" in published
    assert "[← Back to Progress & findings](../../index.html)" in published
    assert "High priority (cross-study)" in published
    assert "Stress response" in published
    assert "Exposure response" in published
    assert "harmful algal bloom, pollutant exposure." in published
    assert "STUDY_A, STUDY_B" in published
    assert "low replication, raw data available" in published
    assert "aree build-cross-species-cards" not in published
    assert "Other molecular layers:\n\n| study | layer |" in published


def test_non_finite_numbers_become_null_so_browsers_can_parse_data_json():
    """A bare NaN in data.json makes Safari/Chrome reject the whole file, which
    broke every cell on the published dashboard."""
    import math

    import numpy as np

    from reporting.dashboard import _finite

    raw = {"a": float("nan"), "b": [np.float64("inf"), 1.5, -math.inf], "c": {"d": pd.NA, "e": "x"},
           "f": np.float32(2.0), "g": {3, 1}}
    clean = _finite(raw)
    assert clean == {"a": None, "b": [None, 1.5, None], "c": {"d": None, "e": "x"}, "f": 2.0, "g": [1, 3]}
    json.loads(json.dumps(clean, allow_nan=False))  # strict JSON round-trips
