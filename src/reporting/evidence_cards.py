"""Generate evidence cards for candidate biomarkers.

Every ranked candidate — including every "emerging" one — is written to
`reports/evidence_cards/candidates.tsv` with its full component breakdown, so
the complete ranking is auditable. A markdown card is rendered for the
candidates that carry at least one significant signal: a BH-adjusted pooled
p-value at or below the threshold, or a contributing study that itself
reported an adjusted p at or below it. The second clause is what keeps
conflicting-direction candidates on the page: two studies that each report a
significant effect in opposite directions pool to nothing, and that conflict
must be surfaced, not hidden.

A genome-wide pool produces a candidate per gene. Rendering ~30,000 cards for
genes that show no signal anywhere takes tens of minutes and buries the
reader; the threshold is what makes the card set readable. Pass
`all_cards=True` (CLI: `--all-cards`) to render every candidate regardless.

The directory mirrors the latest build: a card this build did not write is
deleted, so a candidate that no longer qualifies (it lost its significant
signal, its study was withdrawn, or the build was filtered) leaves no card
behind. Only cards directly in `reports/evidence_cards/` are touched; the
cross-species cards in its `cross_species/` subdirectory belong to their own
builder.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from common import REPORTS_DIR, load_vocab, species_term_for_taxid
from harmonize.core import load_evidence_table
from mappings.metabolite_links import (
    LINK_TYPE_TRANSPORTER,
    MAX_GENES_PER_COMPOUND,
    links_for_partition,
)
from meta_analysis.run import run_meta_analysis
from prioritize.rank import (
    METABOLITE_LAYER,
    EvidenceIndex,
    _partition_value,
    add_partition_columns,
    build_candidates,
    contrast_suffix,
    contrast_type_of,
    sort_candidates,
)
from prioritize.unpooled import POOLING_STATUS_UNPOOLED, build_unpooled_candidates

EVIDENCE_CARDS_DIR = REPORTS_DIR / "evidence_cards"
DEFAULT_MAX_ADJUSTED_P = 0.05

NEXT_STEP_BY_TIER = {
    "high_priority_cross_study": (
        "Prioritize for targeted validation (e.g. independent-cohort qPCR/Western confirmation) "
        "and functional follow-up."
    ),
    "multi_omics_convergence": (
        "Investigate the regulatory link across molecular layers (e.g. paired methylation/expression "
        "measurement in the same individuals) before committing to validation."
    ),
    "metabolite_linked_convergence": (
        "Measure the metabolite and the linked enzyme's transcript or activity in the same animals "
        "and the same stressor before treating the link as biological; the current link is KEGG "
        "reaction annotation transferred by orthology, not a measured relationship."
    ),
    "emerging": (
        "Requires replication in an independent study before further validation investment."
    ),
}

# What a candidate's evidence class licenses you to say. The tier says how well
# replicated the signal is; these say what it is a signal *of*. A reader who
# sees only `high_priority_cross_study` will read "resilience biomarker", which
# is wrong for every candidate whose contributing studies never measured a
# resilience outcome.
# What the comparison behind the evidence contrasts. The evidence class says
# what was measured; this says when and between whom.
CONTRAST_TYPE_STATEMENT = {
    "baseline_phenotype_difference": (
        "The contributing comparisons contrast groups that differ in resilience (line, family, "
        "population, ploidy or age), sampled under **common unstressed conditions**. A difference "
        "here exists before any stress, which is what a predictive marker needs. Groups that differ "
        "in origin differ in more than resilience, so replication across independent group pairs, "
        "and ultimately pre-challenge sampling of individuals whose survival is then recorded, is "
        "what separates a marker from a background difference."
    ),
    "phenotype_difference_under_exposure": (
        "The contributing comparisons contrast groups that differ in resilience, sampled **during or "
        "after a challenge**. A difference here may be a cause of the outcome or a consequence of it "
        "(sicker animals express different genes), so it does not by itself predict resilience "
        "before stress."
    ),
    "exposure_response": (
        "The contributing comparisons contrast a **treatment with a control**. They show how the "
        "feature responds to the exposure, not whether it differs between resilient and susceptible "
        "animals."
    ),
    "phenotype_by_exposure_interaction": (
        "The contributing comparisons contrast **how two groups respond** to the same exposure. A "
        "difference here is a difference in response, not a baseline difference."
    ),
}

EVIDENCE_CLASS_STATEMENT = {
    "resilience_associated": (
        "The contributing studies measured a **resilience outcome** (survival, tolerance, or "
        "recovery), so this association is with resilience itself rather than with exposure alone."
    ),
    "disease_associated": (
        "The contributing studies measured a **disease outcome or challenge response**, not a "
        "resilience outcome. This is evidence that the feature responds to, or tracks with, "
        "disease state — *not* evidence that it distinguishes resistant animals from susceptible "
        "ones. Establishing that requires a study in which survival or pathogen load was measured "
        "per animal."
    ),
    "stress_response": (
        "The contributing studies measured a **stress response**, not a resilience outcome. A "
        "consistent response to a stressor is expected of many genes and does not imply the "
        "responding animals fared better."
    ),
    "exposure_only": (
        "The contributing studies report **exposure only** — a treatment was applied but no "
        "phenotype was measured. Treat this as a context annotation, not biomarker evidence."
    ),
}

CONTEXT_REPLICATION_STATEMENT = {
    "single_study": (
        "Only one study contributes, so nothing here is replicated."
    ),
    "single_context": (
        "The contributing studies share one stressor, one tissue, and one life stage. The finding "
        "is replicated across studies but not across biological contexts, so its generality beyond "
        "this context is untested."
    ),
    # multi_context is built per candidate by _context_statement: a blanket
    # "spans several contexts" would overclaim for the real OsHV-1 pool, where
    # only life stage varies and the stressor is identical in both studies.
}


def _context_statement(candidate: dict) -> str:
    """What replication across contexts this candidate actually has.

    Names the dimensions that vary and the ones that do not, rather than
    asserting generality the pool has not established."""
    replication = candidate.get("context_replication", "single_study")
    if replication != "multi_context":
        return CONTEXT_REPLICATION_STATEMENT.get(
            replication, CONTEXT_REPLICATION_STATEMENT["single_study"]
        )

    dimensions = {
        "stressor": len([x for x in str(candidate.get("pooled_stressors") or "").split("|") if x]),
        "tissue": int(candidate.get("distinct_tissues") or 0),
        "life stage": int(candidate.get("distinct_life_stages") or 0),
    }
    varies = sorted(name for name, n in dimensions.items() if n > 1)
    constant = sorted(name for name, n in dimensions.items() if n == 1)
    sentence = (
        f"The contributing studies differ in {_join(varies)}, so the signal is not specific to a "
        f"single {_join(varies, 'or')}."
    )
    if constant:
        sentence += (
            f" They share the same {_join(constant)}, so generality beyond "
            f"{'that' if len(constant) == 1 else 'those'} is untested."
        )
    return sentence


def _join(items: list, conjunction: str = "and") -> str:
    if len(items) <= 1:
        return items[0] if items else ""
    return f"{', '.join(items[:-1])} {conjunction} {items[-1]}"

# The next step that actually advances the evidence, which depends on what is
# missing — replication, a measured phenotype, or a mechanism — not only on tier.
NEXT_STEP_BY_EVIDENCE_CLASS = {
    "disease_associated": (
        "Before validation spend, close the phenotype gap: measure this feature in animals whose "
        "survival or pathogen load was recorded individually, so the association can be tested "
        "against resistance rather than against infection status."
    ),
    "stress_response": (
        "Before validation spend, close the phenotype gap: pair this measurement with a recorded "
        "resilience outcome, so a stress response can be distinguished from a protective one."
    ),
    "exposure_only": (
        "Not actionable as a biomarker candidate until a phenotype is measured in a study "
        "contributing to it."
    ),
}

FOREST_COLUMNS = [
    "study_id", "comparison_id", "tissue", "life_stage", "stressor", "effect_size",
    "effect_size_type", "standard_error", "p_value", "adjusted_p_value",
    "molecular_direction", "mapping_confidence",
]
OTHER_OMICS_COLUMNS = [
    "study_id", "feature_type", "_layer", "phenotype", "tissue", "molecular_direction",
    "effect_size", "adjusted_p_value", "mapping_confidence", "_significant",
]


def _slug(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value))


def _fmt(value, spec: str = ".3g", missing: str = "n/a") -> str:
    if value is None or value != value:
        return missing
    return format(value, spec)


def _forest_points(index: EvidenceIndex, candidate: dict) -> list:
    subset = index.for_candidate(candidate)
    contributing_ids = set(str(candidate.get("contributing_evidence_ids") or "").split("|"))
    points = subset[FOREST_COLUMNS + ["evidence_id"]].to_dict("records")
    for point in points:
        point["included_in_pool"] = str(point.pop("evidence_id")) in contributing_ids
    return points


def _other_omics_context(index: EvidenceIndex, candidate: dict) -> list:
    """Evidence for this same standardized feature from OTHER molecular layers.

    Every row is shown, under any phenotype, so the reader can see all adjacent
    evidence. Each row is marked `counts_as_convergent_support` when it is for
    this candidate's own phenotype AND its study reported adjusted p <= 0.05 —
    those are the only rows the multi_omics_convergence gate credits."""
    other = index.other_layers(candidate)
    rows = other[OTHER_OMICS_COLUMNS].drop_duplicates().to_dict("records")
    for row in rows:
        row["layer"] = row.pop("_layer")
        row["significant"] = bool(row.pop("_significant"))
        row["same_phenotype"] = row["phenotype"] == candidate["phenotype"]
        row["counts_as_convergent_support"] = row["same_phenotype"] and row["significant"]
    return rows


EXCLUSION_REASON_TEXT = {
    "currency_metabolite": "currency metabolite (data/mappings/currency_metabolites.yaml); never used as a link",
    "hub_compound": f"hub compound reaching more than {MAX_GENES_PER_COMPOUND} genes; not credited",
    "no_reaction_in_table": "no enzyme or transporter link for this compound in the link table",
}


def _linked_omics_context(index: EvidenceIndex, candidate: dict) -> dict:
    """Evidence reached through a metabolite <-> gene link, for the card.

    Every linked record is shown, under any phenotype. A row counts toward
    `metabolite_linked_convergence` only when its link is credited, it is for
    this candidate's own phenotype, its study reported adjusted p <= 0.05, and
    its layer is not already a shared-identifier supporting layer."""
    table = links_for_partition(_partition_value(candidate["simulated"]),
                                _partition_value(candidate["species_taxid"]))
    is_metabolite = candidate.get("molecular_layer") == METABOLITE_LAYER
    supporting = {x for x in str(candidate.get("supporting_layers") or "").split("|") if x}
    rows = []
    for record in index.linked_records(candidate).to_dict("records"):
        link = record["_link"]
        same_phenotype = record["phenotype"] == candidate["phenotype"]
        significant = bool(record["_significant"])
        rows.append({
            "study_id": record["study_id"],
            "layer": record["_layer"],
            "linked_feature": index.linked_feature_id(link, is_metabolite),
            "kegg_compound": link.kegg_compound,
            "link_type": link.link_type,
            "via": link.via,
            "link_basis": link.link_basis,
            "brite_family": link.brite_family,
            "ko": link.ko,
            "equation_side": link.equation_side,
            "link_confidence": link.link_confidence,
            "n_genes_for_compound": link.n_genes_for_compound,
            "credited": link.credited,
            "phenotype": record["phenotype"],
            "stressor": record["stressor"],
            "molecular_direction": record["molecular_direction"],
            "effect_size": record["effect_size"],
            "adjusted_p_value": record["adjusted_p_value"],
            "same_phenotype": same_phenotype,
            "significant": significant,
            "counts": (link.credited and same_phenotype and significant
                       and record["_layer"] not in supporting),
        })
    exclusions = (
        [{"kegg_compound": e.kegg_compound, "reason": e.reason, "link_type": e.link_type}
         for e in table.excluded_for_metabolite(candidate["feature_id_standardized"])]
        if is_metabolite and table.available else []
    )
    return {"table": table, "rows": rows, "exclusions": exclusions, "is_metabolite": is_metabolite}


def _linked_section(candidate: dict, linked: dict) -> list:
    # A gene with no linked metabolite evidence gets no section: the table's
    # status is reported on every metabolite card and in candidates.tsv instead.
    if not linked["is_metabolite"] and not linked["rows"]:
        return []
    table = linked["table"]
    lines = ["", "### Metabolite–gene links (biochemical; weaker than shared gene identity)"]
    if not table.available:
        lines.append(
            f"No metabolite–gene link table for this partition (`{table.status}`). "
            + ("Build it with `aree build-metabolite-links`; until then metabolomics evidence cannot "
               "be linked to gene-level evidence for this species." if table.status == "not_built"
               else "Links are only defined for species with a registered table.")
        )
        return lines
    lines.append(
        "These links come from KEGG annotation, not from measurement. An `enzyme` link means the "
        "linked gene's product is *annotated* (by KEGG orthology transfer) to catalyse a reaction in "
        "which the metabolite takes part. A link does not mean the gene regulates, or controls the level of, "
        "the metabolite. KEGG writes reactions as reversible equations, so the side the compound is "
        "on does not say whether it is consumed or produced. Linked layers do not add to this "
        "candidate's score."
    )
    if any(r["link_type"] == LINK_TYPE_TRANSPORTER for r in linked["rows"]):
        lines.append("")
        lines.append(
            "**Transporter links** are weaker still. KEGG BRITE ko02000 confirms only that the KO is a "
            "transporter and names its family; it records no substrates, so the metabolite was assigned "
            "to the transporter by AREE curation (`data/mappings/transporter_substrates.tsv`). "
            "`ko_definition` means KEGG's KO definition names the compound; `substrate_class` means it "
            "names only a class (e.g. monocarboxylic acids) and the compound is a curator's call from the "
            "characterized human family members. Transporter links are always `inferred`, and a "
            "transporter moves a metabolite between compartments rather than making or consuming it."
        )
    families = sorted({r["brite_family"] for r in linked["rows"] if r["brite_family"]})
    if families:
        lines.append("")
        lines.append("Transporter families (KEGG BRITE ko02000): " + "; ".join(f"`{f}`" for f in families) + ".")
    lines.append("")
    lines.append(f"Link table: {table.label()}.")
    stressors = {r["stressor"] for r in linked["rows"] if r["counts"]}
    own_stressors = {x for x in str(candidate.get("pooled_stressors") or "").split("|") if x}
    if stressors and own_stressors and not stressors <= own_stressors:
        lines.append("")
        lines.append(
            f"⚠️ The linked support comes from a different stressor (`{'|'.join(sorted(stressors))}`) "
            f"than this candidate's own evidence (`{'|'.join(sorted(own_stressors))}`). Same "
            "phenotype, different exposure: treat as a hypothesis connecting two experiments."
        )
    if linked["rows"]:
        lines.append("")
        lines.append("Only rows marked **yes** in the last column count toward "
                     "`metabolite_linked_convergence`:")
        lines.append("")
        lines.append("| study | layer | linked feature | compound | link type | via | KO | side | basis | "
                     "link confidence | genes for compound | credited | phenotype | stressor | direction | "
                     "effect | adj. p | counts |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in linked["rows"]:
            lines.append(
                f"| {r['study_id']} | {r['layer']} | {r['linked_feature']} | {r['kegg_compound']} | "
                f"{r['link_type']} | {r['via']} | {r['ko']} | {r['equation_side'] or '—'} | "
                f"{r['link_basis']} | {r['link_confidence']} | "
                f"{r['n_genes_for_compound']} | {'yes' if r['credited'] else 'no (hub)'} | {r['phenotype']} | "
                f"{r['stressor']} | {r['molecular_direction']} | {_fmt(r['effect_size'], '.3f')} | "
                f"{_fmt(r['adjusted_p_value'])} | {'**yes**' if r['counts'] else 'no'} |"
            )
    else:
        lines.append("")
        lines.append("No evidence in other layers for any feature linked to this one.")
    if linked["exclusions"]:
        lines.append("")
        lines.append("Compounds this metabolite resolves to that contribute no credited link:")
        for e in linked["exclusions"]:
            scope = f" ({e['link_type']} links)" if e.get("link_type") else ""
            lines.append(f"- `{e['kegg_compound']}`{scope}: "
                         f"{EXCLUSION_REASON_TEXT.get(e['reason'], e['reason'])}")
    return lines


def has_significant_signal(candidate: dict, forest_points: list, max_adjusted_p: float) -> bool:
    """Does anything about this candidate clear the significance threshold?

    Either the pooled estimate does (BH-adjusted within its family), or at
    least one contributing study reported an adjusted p that does.
    """
    pooled_q = candidate.get("adjusted_p_value")
    if pooled_q is not None and pooled_q == pooled_q and pooled_q <= max_adjusted_p:
        return True
    return any(
        p["adjusted_p_value"] is not None
        and p["adjusted_p_value"] == p["adjusted_p_value"]
        and p["adjusted_p_value"] <= max_adjusted_p
        for p in forest_points
    )


def _card_markdown(candidate: dict, forest_points: list, other_omics: list, phenotype_label: str,
                   linked: dict | None = None) -> str:
    lines = []
    lines.append(f"# Evidence card: {candidate['feature_id_standardized']} — {phenotype_label}")
    lines.append("")
    lines.append(f"**Tier:** `{candidate['tier']}`  **Score:** {candidate['score']} / 100")
    evidence_class = candidate.get("evidence_class", "exposure_only")
    lines.append(f"**Evidence class:** `{evidence_class}`  "
                 f"**Context replication:** `{candidate.get('context_replication', 'single_study')}`")
    lines.append(f"**Contrast type:** `{contrast_type_of(candidate)}`"
                 + ("  **Predictive baseline candidate**" if candidate.get("is_predictive_baseline") else ""))
    lines.append("")
    lines.append("> AREE candidate scores are associations across available evidence, not validated biomarkers. "
                  "See Limitations below before acting on this card.")
    lines.append("")
    lines.append("## What this evidence does and does not show")
    lines.append(EVIDENCE_CLASS_STATEMENT.get(evidence_class, EVIDENCE_CLASS_STATEMENT["exposure_only"]))
    lines.append("")
    lines.append(CONTRAST_TYPE_STATEMENT[contrast_type_of(candidate)])
    lines.append("")
    lines.append(_context_statement(candidate))
    lines.append("")
    lines.append(f"Stressor(s) behind the pooled estimate: "
                 f"`{candidate.get('pooled_stressors') or 'none recorded'}`.")
    lines.append("")
    lines.append("## Candidate identifiers")
    lines.append(f"- Standardized feature ID: `{candidate['feature_id_standardized']}`")
    lines.append(f"- Feature type: `{candidate['feature_type']}`")
    term = species_term_for_taxid(candidate["species_taxid"])
    if term is not None:
        lines.append(f"- Species: *{term['scientific_name']}* ({term['label']})")
    lines.append(f"- Species taxid: `{candidate['species_taxid']}`")
    orthogroup = candidate.get("orthogroup_id")
    if isinstance(orthogroup, str) and orthogroup:
        lines.append(
            f"- Ortholog context: orthogroup `{orthogroup}`. This card pools evidence from one "
            "species only; evidence from another species is never pooled with this one. Where "
            "another species has evidence for the same orthogroup, the cross-species estimate is "
            "on its own card under `evidence_cards/cross_species/` (`aree build-cross-species-cards`)."
        )
    else:
        lines.append(
            "- Ortholog context: no orthogroup assigned. This card pools evidence from one species "
            "only; evidence from another species is never pooled with this one, and this feature "
            "cannot be compared across species until it is in an orthogroup."
        )
    simulated = _partition_value(candidate["simulated"]) == "true"
    lines.append(f"- Data origin: `{'simulated' if simulated else 'real'}`")
    lines.append(f"- Mapping confidence across contributing studies: {candidate['mapping_confidences']}")
    lines.append("")
    lines.append("## Evidence summary")
    lines.append(f"- Phenotype context: `{candidate['phenotype']}`")
    lines.append(f"- Independent studies supporting: {candidate['k_studies']} ({candidate['studies']})")
    lines.append(f"- Total biological sample size pooled: {candidate['total_sample_size']}")
    lines.append(f"- Pooled effect size: {candidate['pooled_effect']:.3f} "
                 f"(95% CI {candidate['ci_lower']:.3f} to {candidate['ci_upper']:.3f})")
    lines.append(f"- Pooled p-value: {_fmt(candidate['p_value'])}")
    n_tests = candidate.get("n_tests_in_family")
    # Float once unpooled rows (which have no test family) share the frame.
    n_tests = int(n_tests) if n_tests is not None and n_tests == n_tests else None
    lines.append(
        f"- Pooled p-value, BH-adjusted across the {_fmt(n_tests, 'd')} features tested for "
        f"`{candidate['phenotype']}` / `{candidate['feature_type']}` in this partition: "
        f"{_fmt(candidate.get('adjusted_p_value'))}"
    )
    n_unpooled = candidate.get("n_excluded_unpoolable") or 0
    if n_unpooled == n_unpooled and n_unpooled > 0:
        lines.append(
            f"- Records left out of the pool for lack of a standard error or unadjusted p-value: "
            f"{int(n_unpooled)} ({candidate.get('excluded_studies')}). They appear below with "
            "`pooled = no`; their effects are shown but carry no weight in the estimate."
        )
    lines.append(f"- Direction consistency across studies: {candidate['direction_consistency']:.2f}")
    lines.append(f"- Heterogeneity (I²): {candidate['i_squared']:.1f}%")
    if candidate["direction_consistency"] < 0.7 and candidate["k_studies"] >= 2:
        lines.append("- ⚠️ **Conflicting direction across studies** — treat as context-dependent, not a "
                      "stable biomarker, until the source of heterogeneity is resolved.")
    lines.append("")
    lines.append("## Per-study evidence (forest-plot data)")
    # The comparison names the arms (treatment_vs_control), which is what gives
    # the effect's sign its meaning.
    lines.append("| study | comparison | tissue | life stage | stressor | effect | SE | p | adj. p | pooled | "
                 "direction | mapping confidence |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for p in forest_points:
        lines.append(
            f"| {p['study_id']} | {p.get('comparison_id', '')} | {p['tissue']} | {p['life_stage']} | {p['stressor']} | "
            f"{p['effect_size']:.3f} | {_fmt(p['standard_error'], '.3f')} | {_fmt(p['p_value'])} | "
            f"{_fmt(p['adjusted_p_value'])} | "
            f"{'yes' if p['included_in_pool'] else 'no'} | {p['molecular_direction']} | "
            f"{p['mapping_confidence']} |"
        )
    lines.append("")
    lines.append("## Multi-omics context")
    own_layer = candidate.get("molecular_layer", candidate["feature_type"])
    supporting = [x for x in str(candidate.get("supporting_layers") or "").split("|") if x]
    lines.append(
        f"This candidate's own layer is `{own_layer}`. Layers with a significant record "
        f"(adjusted p ≤ 0.05) for this feature under `{candidate['phenotype']}`: "
        f"{', '.join(f'`{x}`' for x in supporting) if supporting else 'none'}."
    )
    if candidate.get("is_multi_omics_convergence"):
        lines.append(
            "**How the layers were linked:** each layer's records were mapped to the same "
            f"standardized identifier `{candidate['feature_id_standardized']}` "
            f"(mapping confidence: {candidate['mapping_confidences']}); the link is shared gene "
            "identity, not a measured regulatory relationship. Direction across layers is shown "
            "below and is not required to agree."
        )
    if other_omics:
        lines.append("")
        lines.append("Evidence for this same standardized feature from other molecular layers, under any "
                      "phenotype. Only rows marked **yes** in the last column count toward convergence; the "
                      "rest are shown so adjacent evidence is not hidden:")
        lines.append("")
        lines.append("| study | layer | feature type | phenotype | tissue | direction | effect | adj. p | same phenotype | significant | counts |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
        for o in other_omics:
            lines.append(
                f"| {o['study_id']} | {o['layer']} | {o['feature_type']} | {o['phenotype']} | {o['tissue']} | "
                f"{o['molecular_direction']} | {o['effect_size']:.3f} | {_fmt(o['adjusted_p_value'])} | "
                f"{'yes' if o['same_phenotype'] else 'no'} | {'yes' if o['significant'] else 'no'} | "
                f"{'**yes**' if o['counts_as_convergent_support'] else 'no'} |"
            )
    else:
        lines.append("")
        lines.append("No evidence from other molecular layers for this standardized feature yet.")
    if candidate.get("is_metabolite_linked_convergence"):
        lines.append("")
        lines.append(
            "**How the layers were linked:** not by a shared identifier. Layer(s) "
            f"{', '.join(f'`{x}`' for x in str(candidate.get('linked_layers')).split('|'))} were linked "
            f"through metabolite–enzyme annotation ({candidate.get('linked_features')}; link confidence: "
            f"{candidate.get('link_confidences')}). This is a weaker kind of convergence than shared gene "
            "identity and is ranked below it."
        )
    if linked is not None:
        lines.extend(_linked_section(candidate, linked))
    lines.append("")
    lines.append("## Limitations")
    lines.append(f"- Quality flags present across contributing evidence: {candidate['quality_flags_union'] or 'none recorded'}")
    lines.append("- This candidate reflects association, not confirmed mechanistic causation.")
    if evidence_class != "resilience_associated":
        lines.append(f"- No contributing study measured a resilience outcome; the evidence class is "
                     f"`{evidence_class}`. A strong tier here means well-replicated evidence of that "
                     "class, not a resilience biomarker.")
    if simulated:
        lines.append("- This card contains simulated demo evidence; do not cite it as real evidence.")
    lines.append("")
    lines.append("## Recommended next validation step")
    # The phenotype gap outranks the replication gap: confirming an expression
    # difference that was never tied to an outcome does not make it a biomarker.
    phenotype_gap_step = NEXT_STEP_BY_EVIDENCE_CLASS.get(evidence_class)
    if phenotype_gap_step:
        lines.append(phenotype_gap_step)
        lines.append("")
        lines.append(f"Once a resilience outcome is available, the tier-appropriate step is: "
                     f"{NEXT_STEP_BY_TIER.get(candidate['tier'], NEXT_STEP_BY_TIER['emerging'])}")
    else:
        lines.append(NEXT_STEP_BY_TIER.get(candidate["tier"], NEXT_STEP_BY_TIER["emerging"]))
    lines.append("")
    return "\n".join(lines)


def _unpooled_card_markdown(candidate: dict, forest_points: list, phenotype_label: str) -> str:
    """Card for a feature whose evidence could not enter any pooled estimate."""
    evidence_class = candidate.get("evidence_class", "exposure_only")
    simulated = _partition_value(candidate["simulated"]) == "true"
    lines = [
        f"# Evidence card: {candidate['feature_id_standardized']} — {phenotype_label}",
        "",
        f"**Tier:** `{candidate['tier']}`  **Score:** not scored (unpooled)",
        f"**Evidence class:** `{evidence_class}`  **Pooling status:** `{POOLING_STATUS_UNPOOLED}`",
        f"**Contrast type:** `{contrast_type_of(candidate)}`",
        "",
        "> This feature has no pooled estimate. Every record below comes from a source that reports "
        "neither a standard error nor an unadjusted p-value — typically an author-curated, "
        "significance-filtered DEG list — so it cannot be weighted, pooled, or scored. Effects from "
        "such a list are selected for being large and significant and will overstate the true "
        "effect. Read this card as a pointer to a reported result, not as an estimate.",
        "",
        "## What this evidence does and does not show",
        EVIDENCE_CLASS_STATEMENT.get(evidence_class, EVIDENCE_CLASS_STATEMENT["exposure_only"]),
        "",
        CONTRAST_TYPE_STATEMENT[contrast_type_of(candidate)],
        "",
        CONTEXT_REPLICATION_STATEMENT["single_study"],
        "",
        "## Candidate identifiers",
        f"- Standardized feature ID: `{candidate['feature_id_standardized']}`",
        f"- Feature type: `{candidate['feature_type']}`",
        f"- Species taxid: `{candidate['species_taxid']}`",
        f"- Data origin: `{'simulated' if simulated else 'real'}`",
        f"- Mapping confidence: {candidate['mapping_confidences']}",
        "",
        "## Reported evidence (not pooled)",
        f"- Phenotype context: `{candidate['phenotype']}`",
        f"- Source studies: {candidate['excluded_studies']}",
        "",
        "| study | comparison | tissue | life stage | stressor | effect | adj. p | direction | mapping confidence |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for p in forest_points:
        lines.append(
            f"| {p['study_id']} | {p['comparison_id']} | {p['tissue']} | {p['life_stage']} | "
            f"{p['stressor']} | {_fmt(p['effect_size'], '.3f')} | {_fmt(p['adjusted_p_value'])} | "
            f"{p['molecular_direction']} | {p['mapping_confidence']} |"
        )
    lines += [
        "",
        "## Limitations",
        f"- Quality flags present: {candidate['quality_flags_union'] or 'none recorded'}",
        "- No standard error or unadjusted p-value: not pooled, not scored, not eligible for any "
        "tier above `emerging`. See the source study's registry `limitations` for its design caveats.",
        "- This candidate reflects association, not confirmed mechanistic causation.",
    ]
    if simulated:
        lines.append("- This card contains simulated demo evidence; do not cite it as real evidence.")
    lines += [
        "",
        "## Recommended next validation step",
        "Obtain the full result table (all genes, with standard errors or unadjusted p-values) from "
        "the authors or by raw-data reanalysis so this evidence can be pooled; otherwise "
        + NEXT_STEP_BY_TIER["emerging"][0].lower() + NEXT_STEP_BY_TIER["emerging"][1:],
        "",
    ]
    return "\n".join(lines)


def _card_slug(candidate: dict) -> str:
    origin = "simulated" if _partition_value(candidate["simulated"]) == "true" else "real"
    return _slug(
        f"{candidate['feature_id_standardized']}_{candidate['phenotype']}_"
        f"{candidate['feature_type']}_{origin}_taxid{candidate['species_taxid']}"
        f"{contrast_suffix(candidate)}"
    )


def rank_all_candidates(
    evidence_df: pd.DataFrame,
    phenotype: str | None,
    feature_type: str | None,
    index: EvidenceIndex | None = None,
) -> pd.DataFrame:
    """Meta-analyze and rank every candidate matching the filters, one evidence pass."""
    scope = evidence_df
    if phenotype:
        scope = scope[scope["phenotype"] == phenotype]
    feature_types = [feature_type] if feature_type else sorted(scope["feature_type"].dropna().unique())
    if index is None and feature_types:
        index = EvidenceIndex(evidence_df)

    frames = []
    for ftype in feature_types:
        meta_df = run_meta_analysis(phenotype=phenotype, feature_type=ftype, evidence_df=evidence_df)
        if len(meta_df):
            frames.append(build_candidates(meta_df, evidence_df, index=index))
    pooled = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    # Features whose evidence is entirely unpoolable get an unscored `emerging`
    # row instead of vanishing (prioritize/unpooled.py).
    unpooled = build_unpooled_candidates(evidence_df, pooled, phenotype, feature_type)
    if len(unpooled):
        frames.append(unpooled)
    if not frames:
        return pd.DataFrame()
    return sort_candidates(pd.concat(frames, ignore_index=True))


@dataclass
class CardBuildResult:
    index: list                  # one entry per card written (also saved as index.json)
    n_candidates: int            # every ranked candidate, written or not
    candidates_path: Path | None # reports/evidence_cards/candidates.tsv, or None if no candidates
    n_stale_removed: int = 0     # cards from an earlier build that this one did not write


def build_evidence_cards(
    phenotype: str | None = None,
    feature_type: str | None = None,
    max_adjusted_p: float = DEFAULT_MAX_ADJUSTED_P,
    all_cards: bool = False,
) -> list:
    """Rank candidates, write `candidates.tsv` for all of them, and render a
    markdown card for each one that carries a significant signal.

    Returns the index of cards written (also saved as `index.json`).
    """
    return build_evidence_cards_report(phenotype, feature_type, max_adjusted_p, all_cards).index


def build_evidence_cards_report(
    phenotype: str | None = None,
    feature_type: str | None = None,
    max_adjusted_p: float = DEFAULT_MAX_ADJUSTED_P,
    all_cards: bool = False,
) -> CardBuildResult:
    evidence = add_partition_columns(load_evidence_table())
    index = EvidenceIndex(evidence)
    candidates_df = rank_all_candidates(evidence, phenotype, feature_type, index=index)
    if len(candidates_df) == 0:
        return CardBuildResult(index=[], n_candidates=0, candidates_path=None)

    EVIDENCE_CARDS_DIR.mkdir(parents=True, exist_ok=True)
    phenotype_vocab = load_vocab("phenotype_ontology")

    card_files = []
    written = []
    for candidate in candidates_df.to_dict("records"):
        if not all_cards:
            pooled_q = candidate.get("adjusted_p_value")
            pooled_sig = pooled_q is not None and pooled_q == pooled_q and pooled_q <= max_adjusted_p
            if not pooled_sig and not index.has_significant_record(candidate, max_adjusted_p):
                card_files.append("")
                continue
        forest_points = _forest_points(index, candidate)

        phenotype_label = phenotype_vocab.get(candidate["phenotype"], {}).get("label", candidate["phenotype"])
        card_path = EVIDENCE_CARDS_DIR / f"{_card_slug(candidate)}.md"
        if candidate.get("pooling_status") == POOLING_STATUS_UNPOOLED:
            card_path.write_text(_unpooled_card_markdown(candidate, forest_points, phenotype_label))
        else:
            other_omics = _other_omics_context(index, candidate)
            linked = _linked_omics_context(index, candidate)
            card_path.write_text(_card_markdown(candidate, forest_points, other_omics, phenotype_label, linked))
        card_files.append(str(card_path))
        written.append({
            "feature_id_standardized": candidate["feature_id_standardized"],
            "feature_type": candidate["feature_type"],
            "phenotype": candidate["phenotype"],
            "simulated": candidate["simulated"],
            "species_taxid": candidate["species_taxid"],
            "tier": candidate["tier"],
            "evidence_class": candidate.get("evidence_class"),
            "context_replication": candidate.get("context_replication"),
            "score": candidate["score"],
            "k_studies": candidate["k_studies"],
            "adjusted_p_value": candidate.get("adjusted_p_value"),
            "card_file": str(card_path),
        })

    # index.json and candidates.tsv describe this build only, so the cards must too.
    # glob is not recursive: cross_species/ is left to its own builder.
    keep = {Path(row["card_file"]).name for row in written}
    stale = [p for p in EVIDENCE_CARDS_DIR.glob("*.md") if p.name not in keep]
    for p in stale:
        p.unlink()

    candidates_df = candidates_df.assign(card_file=card_files)
    candidates_path = EVIDENCE_CARDS_DIR / "candidates.tsv"
    candidates_df.to_csv(candidates_path, sep="\t", index=False)
    (EVIDENCE_CARDS_DIR / "index.json").write_text(json.dumps(written, indent=2, default=str))
    return CardBuildResult(index=written, n_candidates=len(candidates_df), candidates_path=candidates_path,
                           n_stale_removed=len(stale))
