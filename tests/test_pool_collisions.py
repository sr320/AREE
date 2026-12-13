"""validate-study must catch comparisons that meta-analysis would refuse to pool.

Meta-analysis rejects two contrasts from one study in one pool. Before this
check, a study PR could pass CI and then break the Pages build on main
(OUC2022_VPARA_CHALLENGE, #154).
"""
from pathlib import Path

import yaml

from common import study_files
from intake.schema_validate import _within_study_pool_collisions, validate_study_file

OUC2022 = "registry/studies/OUC2022_VPARA_CHALLENGE.yaml"


def _comp(cid, **kw):
    base = {
        "comparison_id": cid,
        "contrast_type": "exposure_response",
        "phenotype": "thermal_tolerance",
        "results_file": f"data/studies/X/{cid}.tsv",
    }
    base.update(kw)
    return base


def _study(*comps, assay=("rnaseq",)):
    return {"study_id": "X", "assay_type": list(assay), "comparisons": list(comps)}


def test_two_unflagged_comparisons_with_results_collide():
    errors = _within_study_pool_collisions(_study(_comp("a"), _comp("b")))
    assert len(errors) == 1
    assert "'a', 'b'" in errors[0] and "meta_analysis_primary" in errors[0]


def test_one_primary_keeps_the_others_out():
    study = _study(_comp("a", meta_analysis_primary=True), _comp("b"), _comp("c"))
    assert _within_study_pool_collisions(study) == []


def test_two_primaries_in_one_pool_collide():
    study = _study(_comp("a", meta_analysis_primary=True), _comp("b", meta_analysis_primary=True))
    errors = _within_study_pool_collisions(study)
    assert len(errors) == 1 and "only one" in errors[0]


def test_excluded_comparisons_do_not_pool():
    excl = {"reason": "Confounded with site and genetics; never pool this contrast."}
    study = _study(_comp("a"), _comp("b", exclude_from_meta_analysis=excl))
    assert _within_study_pool_collisions(study) == []


def test_comparisons_without_results_add_nothing():
    study = _study(_comp("a"), _comp("b", results_file=None))
    assert _within_study_pool_collisions(study) == []


def test_different_phenotype_contrast_type_or_assay_do_not_collide():
    assert _within_study_pool_collisions(_study(_comp("a"), _comp("b", phenotype="survival"))) == []
    assert _within_study_pool_collisions(
        _study(_comp("a"), _comp("b", contrast_type="baseline_phenotype_difference"))
    ) == []
    assert _within_study_pool_collisions(
        _study(_comp("a", assay_type="rnaseq"), _comp("b", assay_type="methylation"),
               assay=("rnaseq", "methylation"))
    ) == []


def test_primary_in_another_contrast_type_does_not_restrict_this_one():
    study = _study(
        _comp("base", contrast_type="baseline_phenotype_difference", meta_analysis_primary=True),
        _comp("a"), _comp("b"),
    )
    assert len(_within_study_pool_collisions(study)) == 1


def test_ouc2022_without_its_exclusions_fails_validation(tmp_path, monkeypatch):
    """The registration that broke Pages: four contrasts, none primary, none excluded."""
    import intake.schema_validate as sv

    study = yaml.safe_load(Path(OUC2022).read_text())
    for comp in study["comparisons"]:
        comp.pop("exclude_from_meta_analysis", None)
    real_dir = tmp_path / "studies"
    real_dir.mkdir()
    monkeypatch.setattr(sv, "STUDIES_DIR", real_dir)
    path = real_dir / "OUC2022_VPARA_CHALLENGE.yaml"
    path.write_text(yaml.safe_dump(study, sort_keys=False))

    result = validate_study_file(path)
    assert not result.valid
    assert any("would all pool" in e for e in result.errors)
    assert validate_study_file(OUC2022).valid


def test_every_registered_study_is_free_of_pool_collisions():
    for path in study_files(include_demo=True):
        assert _within_study_pool_collisions(yaml.safe_load(path.read_text())) == [], path.name
