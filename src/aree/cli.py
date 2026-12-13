"""AREE command-line interface.

See README.md for the full command reference.
"""
from __future__ import annotations

import datetime
import json
import os
import subprocess
import sys
from pathlib import Path

import click
from tabulate import tabulate

from aree import __version__
from common import REPO_ROOT
from harmonize.core import harmonize_processed_table, harmonize_study
from intake.ena_samplesheet import ENAError, build_samplesheet
from intake.registry import DuplicateStudyError, list_studies, rebuild_registry, register_study
from intake.run_intake import IntakeError, run_intake
from intake.schema_validate import validate_study_file
from intake.study_claims import ClaimError, registered_on, start_study
from meta_analysis.run import write_meta_analysis
from prioritize.rank import TIER_ORDER
from reporting.dashboard import DEFAULT_OUT_PATH as DEFAULT_DASHBOARD_PATH
from reporting.dashboard import build_dashboard_data
from reporting.evidence_cards import DEFAULT_MAX_ADJUSTED_P, build_evidence_cards_report
from reporting.top_candidates import (
    DEFAULT_CANDIDATES_PATH,
    DEFAULT_OUT_PATH,
    build_top_candidates_summary,
)
from validation.study_scope import check_study_scope


def _today() -> str:
    return datetime.date.today().isoformat()


@click.group()
@click.version_option(version=__version__, prog_name="aree")
def main():
    """AREE — Aquaculture Resilience Evidence Engine."""


@main.command("validate-study")
@click.argument("path", type=click.Path(exists=True))
def validate_study_cmd(path):
    """Validate a study registration YAML file against the schema and controlled vocabularies."""
    result = validate_study_file(path)
    if result.warnings:
        click.echo(click.style("Warnings:", fg="yellow"))
        for w in result.warnings:
            click.echo(f"  - {w}")
    if result.valid:
        click.echo(click.style(f"VALID: {path}", fg="green"))
    else:
        click.echo(click.style(f"INVALID: {path}", fg="red"))
        for e in result.errors:
            click.echo(f"  - {e}")
        sys.exit(1)


@main.command("register-study")
@click.argument("path", type=click.Path(exists=True))
@click.option("--update", "allow_update", is_flag=True, help="Overwrite an existing registry entry for this study_id.")
def register_study_cmd(path, allow_update):
    """Validate and add a study to registry/study_registry.csv (a generated, gitignored index)."""
    try:
        row = register_study(path, allow_update=allow_update)
    except DuplicateStudyError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    except ValueError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    click.echo(click.style(f"Registered {row['study_id']}", fg="green"))


@main.command("list-studies")
@click.option("--include-simulated", is_flag=True, help="Also list the simulated demo studies.")
def list_studies_cmd(include_simulated):
    """List all studies currently in the registry."""
    rows = list_studies(include_simulated=include_simulated)
    if not rows:
        click.echo("No studies in the index yet. Run `aree build-registry` to build it from registry/studies/.")
        return
    click.echo(tabulate(
        [[r["study_id"], r["assay_type"], r["analysis_mode"], r["qc_status"], r["analysis_status"]] for r in rows],
        headers=["study_id", "assay_type", "analysis_mode", "qc_status", "analysis_status"],
    ))


@main.command("study-ids")
@click.option("--simulated", "which", flag_value="simulated", help="Only simulated (demo) studies.")
@click.option("--real", "which", flag_value="real", help="Only real studies.")
def study_ids_cmd(which):
    """Print study_ids, one per line, read from registry/studies/ and registry/demo_studies/.

    `aree study-ids --simulated` is the demo study list the Makefile, CI and the
    Pages build iterate over.
    """
    from common import study_ids

    for sid in study_ids({"simulated": True, "real": False}.get(which)):
        click.echo(sid)


@main.command("build-registry")
@click.option("--strict", is_flag=True, help="Exit non-zero if any study YAML fails validation.")
def build_registry_cmd(strict):
    """Rebuild registry/study_registry.csv from every study YAML.

    The CSV is a generated index and is not committed, so study branches
    developed on different machines never conflict on it.
    """
    rows, invalid = rebuild_registry()
    click.echo(click.style(f"Indexed {len(rows)} studies.", fg="green"))
    for path, errors in invalid.items():
        click.echo(click.style(f"INVALID, left out: {path}", fg="red"))
        for e in errors:
            click.echo(f"  - {e}")
    if invalid and strict:
        sys.exit(1)


@main.command("start-study")
@click.option("--accession", required=True,
              help="Data accession this job covers (e.g. PRJNA690951, GSE12345, PXD002316). Names the branch.")
@click.option("--study-id", "study_id", required=True, help="AREE study_id to register it under.")
@click.option("--dir", "worktree_dir", default=None, type=click.Path(),
              help="Where to create the study's git worktree (default: ../AREE-<STUDY_ID>).")
@click.option("--registered-by", default=None, help="Curator name for the YAML (default: git user.name).")
@click.option("--machine", default=None, help="Machine name recorded in the PR (default: this host's short name).")
@click.option("--no-push", is_flag=True, help="Create the branch and stubs locally only; nothing is claimed.")
@click.option("--no-pr", is_flag=True, help="Push the claim but do not open a draft PR.")
def start_study_cmd(accession, study_id, worktree_dir, registered_by, machine, no_push, no_pr):
    """Claim one study for this machine: branch study/<ACCESSION>/<STUDY_ID>, stub YAML + config, draft PR.

    Refuses an accession or study_id already registered on main or already
    claimed by another study/ branch. Pushing the branch is the claim; if
    another machine pushed it first, the push is rejected and nothing is
    downloaded. See docs/parallel_study_runs.md.
    """
    if registered_by is None:
        registered_by = subprocess.run(["git", "config", "user.name"], capture_output=True,
                                       text=True, cwd=REPO_ROOT).stdout.strip() or "unknown"
    try:
        res = start_study(accession, study_id, repo=REPO_ROOT, worktree_dir=worktree_dir,
                          registered_by=registered_by, machine=machine,
                          push=not no_push, open_pr=not no_pr)
    except ClaimError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    click.echo(click.style(f"Branch   : {res['branch']}", fg="green"))
    click.echo(f"Worktree : {res['worktree']}")
    for f in res["files"]:
        click.echo(f"  stub   : {f}")
    for f in res["linked"]:
        click.echo(f"  linked : {f} (same drive as this checkout)")
    if not res["linked"]:
        click.echo(click.style("  No data/raw or data/reference/GC[AF]_* symlinks found to copy; link this "
                               "machine's drives into the worktree before running.", fg="yellow"))
    if res["pushed"]:
        click.echo(click.style("Claimed  : branch pushed", fg="green"))
    else:
        click.echo(click.style("NOT claimed: --no-push given; other machines cannot see this study yet.",
                               fg="yellow"))
    if res["pr_url"]:
        click.echo(f"Draft PR : {res['pr_url']}")
    click.echo(f"\nNext: cd {res['worktree']} and follow docs/adding_a_study.md.")


@main.command("check-study-scope")
@click.option("--branch", required=True, help="Head branch name, study/<ACCESSION>/<STUDY_ID>.")
@click.option("--base", default="origin/main", show_default=True, help="Ref the PR merges into.")
def check_study_scope_cmd(branch, base):
    """Fail if a study PR changes files its study does not own (run by CI on study/ branches)."""
    from common import load_yaml, study_yaml_path
    from intake.study_claims import parse_branch

    diff = subprocess.run(["git", "diff", "--name-only", f"{base}...HEAD"], capture_output=True,
                          text=True, cwd=REPO_ROOT)
    if diff.returncode != 0:
        click.echo(click.style(diff.stderr.strip(), fg="red"))
        sys.exit(1)
    changed = [p for p in diff.stdout.splitlines() if p]
    parsed = parse_branch(branch)
    yaml_path = study_yaml_path(parsed[1]) if parsed else None
    study = load_yaml(yaml_path) if yaml_path and yaml_path.exists() else None
    errors, warnings = check_study_scope(branch, changed, study, registered_on(base, REPO_ROOT))
    for w in warnings:
        click.echo(click.style(f"WARNING: {w}", fg="yellow"))
    for e in errors:
        click.echo(click.style(f"ERROR: {e}", fg="red"))
    if errors:
        sys.exit(1)
    click.echo(click.style(f"{branch}: {len(changed)} changed files, all owned by the study.", fg="green"))


@main.command("fetch-samplesheet")
@click.option("--bioproject", required=True, help="ENA/SRA BioProject accession, e.g. PRJNA1329250.")
@click.option("--study", "study_id", required=True, help="AREE study_id this project will be registered under.")
@click.option("--condition-attribute", "condition_attributes", multiple=True, required=True,
              help="Sample attribute defining an experimental group. Repeatable; "
                   "values are combined in order to form the `condition` column. "
                   "May also name a group from --label-pattern.")
@click.option("--attribute", "extra_attributes", multiple=True,
              help="Additional sample attribute to carry into the sheet (repeatable).")
@click.option("--label-field", default=None,
              help="ENA run-report field holding per-library design labels (e.g. experiment_title), "
                   "for projects that deposit all libraries under one BioSample.")
@click.option("--label-pattern", default=None,
              help="Regex with named groups applied to --label-field; each group becomes an attribute "
                   "and the matched text becomes sample_id. Every run must match.")
@click.option("--methylkit-levels", nargs=2, default=None, metavar="CONTROL TREATMENT",
              help="Also write methylkit_samplesheet.csv coding these two condition levels as 0 and 1.")
@click.option("--library-strategy", "library_strategies", multiple=True,
              help="Keep only runs with this ENA library_strategy (repeatable), e.g. RNA-Seq when a "
                   "project also deposits 16S amplicon runs from the same animals. Check that the "
                   "labels are right first: they are submitter-supplied and sometimes wrong.")
@click.option("--design-table", default=None, type=click.Path(exists=True, dir_okay=False),
              help="TSV of design attributes, for projects whose BioSamples do not carry the design "
                   "(e.g. the authors' submission sheet, committed with the study). Its columns become "
                   "attributes; every sample must match exactly one row.")
@click.option("--design-join", default=None,
              help="Deposited sample attribute (e.g. isolate) that matches the design table's column of "
                   "the same name.")
@click.option("--design-source", default=None,
              help="Where the design table came from (URL or citation); recorded in the provenance file.")
@click.option("--out", "out_dir", default=None, type=click.Path(),
              help="Output directory (default: data/studies/<study_id>/).")
def fetch_samplesheet_cmd(bioproject, study_id, condition_attributes, extra_attributes,
                          label_field, label_pattern, methylkit_levels, library_strategies, design_table,
                          design_join, design_source, out_dir):
    """Build a sample sheet + FASTQ manifest from a BioProject's deposited metadata.

    Downloads no sequence data. Reads ENA's run report and sample attributes and
    writes the design, the FASTQ URLs with ENA's MD5s, and a provenance record.
    """
    out_dir = Path(out_dir) if out_dir else REPO_ROOT / "data" / "studies" / study_id
    try:
        report = build_samplesheet(
            bioproject,
            study_id=study_id,
            out_dir=out_dir,
            condition_attributes=list(condition_attributes),
            extra_attributes=list(extra_attributes),
            label_field=label_field,
            label_pattern=label_pattern,
            methylkit_levels=tuple(methylkit_levels) if methylkit_levels else None,
            library_strategies=list(library_strategies) or None,
            design_table=Path(design_table) if design_table else None,
            design_join=design_join,
            design_source=design_source,
        )
    except ENAError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)

    click.echo(f"{report['bioproject']}: {report['n_runs']} runs / {report['n_samples']} samples")
    click.echo(f"  strategies : {', '.join(report['library_strategies'])}")
    click.echo(f"  layouts    : {', '.join(report['library_layouts'])}")
    click.echo(f"  download   : {report['total_fastq_bytes'] / 1e9:.1f} GB of FASTQ")
    click.echo("  groups:")
    for group, n in report["group_sizes"].items():
        click.echo(f"    {group:28} n={n}")

    by_strategy = report.get("group_sizes_by_strategy") or {}
    if len(by_strategy) > 1:
        click.echo(click.style(
            "\nWARNING: this sheet mixes library strategies, so every group size above counts "
            "runs of each. Per strategy:", fg="yellow"))
        for strategy, groups in by_strategy.items():
            click.echo(click.style(
                f"    {strategy:10} " + ", ".join(f"{g} n={n}" for g, n in groups.items()), fg="yellow"))
        click.echo(click.style(
            "  If some runs are another assay (e.g. 16S amplicon from the same animals), re-run "
            "with --library-strategy. Check layouts and read counts first: the label itself can "
            "be wrong (LUTIER2022_OA_TIPPING's AMPLICON runs are RNA-seq).", fg="yellow"))

    smallest = report["min_group_size"]
    if smallest < 3:
        click.echo(click.style(
            f"\nWARNING: smallest group has n={smallest}. Differential expression needs "
            "at least 3 biological replicates per group; this design may not support it.",
            fg="yellow",
        ))
    if report["n_samples"] < report["n_runs"]:
        click.echo(click.style(
            f"\nWARNING: {report['n_runs']} runs share {report['n_samples']} BioSample(s). The "
            "deposit does not establish that libraries are distinct animals; confirm "
            "from the paper or the submitter before treating them as biological replicates.",
            fg="yellow",
        ))
    if report.get("submitted_ftp_runs"):
        runs = report["submitted_ftp_runs"]
        click.echo(click.style(
            f"\nNOTE: ENA has no generated FASTQ for {len(runs)} run(s); the manifest uses the "
            f"submitter's own FASTQ (source=submitted_ftp): {', '.join(runs)}. Their file names "
            "and read headers are the submitter's, not ENA's.", fg="yellow"))
    if report.get("unpaired_files_dropped"):
        click.echo(click.style(
            f"\nNOTE: {len(report['unpaired_files_dropped'])} paired run(s) also carry an unpaired "
            "FASTQ, left out of the manifest and listed in ena_provenance.json.", fg="yellow"))
    if report.get("methylkit_samplesheet"):
        mk = report["methylkit_samplesheet"]
        click.echo(f"  methylKit  : {mk['control_level']}=0 (n={mk['n_control']}), "
                   f"{mk['treatment_level']}=1 (n={mk['n_treatment']})")
    click.echo(click.style(f"\nWrote samplesheet, FASTQ manifest, and provenance to {out_dir}", fg="green"))


@main.command("mirror-fastq")
@click.option("--study", "study_ids", multiple=True,
              help="Mirror this study's BioProject (repeatable), whatever its analysis_status.")
@click.option("--accession", "accessions", multiple=True,
              help="BioProject to mirror (repeatable), registered or not.")
@click.option("--all-studies", is_flag=True,
              help="Default set: every registered study with a FASTQ manifest, harmonized ones included.")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Mirror into this local directory instead of the data host's upload_target.")
@click.option("--staging", default=None, type=click.Path(file_okay=False),
              help="Where files are downloaded and checked before upload "
                   "(default: $AREE_MIRROR_STAGING, else $AREE_RAW/.mirror-staging).")
@click.option("--source", type=click.Choice(["ncbi", "ena"]), default="ncbi", show_default=True,
              help="ncbi: .sra from NCBI's S3 bucket converted with fasterq-dump, ENA as fallback per run; "
                   "ena: ENA's FASTQ only.")
@click.option("--jobs", default=4, show_default=True, help="Runs fetched at once.")
@click.option("--threads", default=4, show_default=True, help="fasterq-dump / pigz threads per run (ncbi).")
@click.option("--tmp", default=None, type=click.Path(file_okay=False),
              help="fasterq-dump scratch, ideally fast local disk (default: <staging>/tmp).")
@click.option("--limit-rate", "rate_mb", default=None, type=float, help="Total download rate cap, MB/s.")
@click.option("--max-gb", default=None, type=float,
              help="Stop starting new runs once this much has been queued in this run.")
@click.option("--library-strategy", "library_strategies", multiple=True,
              help="For an unregistered --accession: mirror only runs with this ENA library_strategy "
                   "(repeatable). Registered studies use their fastq_manifest.tsv.")
@click.option("--no-verify-remote", is_flag=True, help="Skip re-computing each MD5 on the data host.")
@click.option("--plan", "plan_only", is_flag=True, help="Show what is mirrored and what is left; download nothing.")
def mirror_fastq_cmd(study_ids, accessions, all_studies, dest, staging, source, jobs, threads, tmp, rate_mb,
                     max_gb, library_strategies, no_verify_remote, plan_only):
    """Prefetch study FASTQ to the data host (gannet), verified and resumable.

    With no --study or --accession, mirrors every registered study that has a
    FASTQ manifest and is not yet harmonized. Each run is taken from NCBI as
    .sra (MD5-checked), converted with fasterq-dump and checked against ENA's
    read and base counts; ENA's FASTQ (MD5-checked) is the fallback. Safe to
    rerun, e.g. nightly from cron on raven: files already mirrored are skipped,
    partial downloads resume, and a second copy started while one is running
    exits at once. See docs/fastq_mirror.md.
    """
    from intake.fastq_mirror import (
        LocalStore,
        MirrorError,
        SSHStore,
        default_staging,
        load_data_host,
        mirror,
        mirror_targets,
        plan_mirror,
    )

    repo = REPO_ROOT
    every = {t["accession"]: t for t in mirror_targets(repo, None)}
    by_study = {sid: t["accession"] for t in every.values() for sid in t["studies"]}
    if study_ids or accessions:
        unknown = [s for s in study_ids if s not in by_study]
        if unknown:
            raise click.ClickException(
                f"no registered study with a BioProject and a fastq_manifest.tsv: {', '.join(unknown)}")
        accs = list(dict.fromkeys([*(by_study[s] for s in study_ids), *accessions]))
    else:
        accs = [t["accession"] for t in (every.values() if all_studies else mirror_targets(repo))]
    if not accs:
        click.echo("Nothing to mirror: no registered study with a FASTQ manifest is waiting to be analysed.")
        return
    try:
        store = LocalStore(Path(dest)) if dest else SSHStore(load_data_host(repo)["upload_target"])
        if plan_only:
            plans = plan_mirror(repo, accs, store, library_strategies=list(library_strategies) or None)
        else:
            res = mirror(repo, accs, store, staging=Path(staging) if staging else default_staging(repo),
                         jobs=jobs, rate_mb=rate_mb, max_gb=max_gb, verify_remote=not no_verify_remote,
                         source=source, threads=threads, tmp=Path(tmp) if tmp else None,
                         library_strategies=list(library_strategies) or None, log=click.echo)
            if res["locked"]:
                click.echo("Another mirror-fastq is running with this staging directory; nothing to do.")
                return
            plans = res["plans"]
    except MirrorError as exc:
        raise click.ClickException(str(exc)) from None

    just_done = set() if plan_only else set(res["mirrored"])
    rows = []
    for p in plans:
        studies = ", ".join(every.get(p["accession"], {}).get("studies", [])) or "(not registered)"
        if p.get("error"):
            rows.append([p["accession"], studies, "", "", "", "", f"error: {p['error'][:60]}"])
            continue
        todo = [f for f in p["todo"] if f"{p['accession']}/{f['file']}" not in just_done]
        total = sum(int(f["bytes"] or 0) for f in p["files"]) / 1e9
        left = sum(int(f["bytes"] or 0) for f in todo) / 1e9
        state = "complete" if p["files"] and not todo else ("no files" if not p["files"] else "")
        rows.append([p["accession"], studies, len(p["files"]), f"{total:.1f}", len(p["files"]) - len(todo),
                     f"{left:.1f}", state])
    if plan_only:
        click.echo(f"Mirror at {store.label}\n")
    else:
        click.echo(f"\nMirrored {len(res['mirrored'])} file(s), {res['bytes'] / 1e9:.1f} GB this run "
                   f"({res['sources']['ncbi_sra']} converted from NCBI, {res['sources']['ena']} from ENA).\n")
    click.echo(tabulate(rows, headers=["accession", "studies", "files", "GB", "mirrored", "left GB", "state"]))
    for p in plans:
        for n in p.get("notes", []):
            click.echo(click.style(f"  {p['accession']}: {n}", fg="yellow"))
    if not plan_only and res["failed"]:
        click.echo(click.style(f"\n{len(res['failed'])} failed:", fg="red"))
        for what, why in res["failed"]:
            click.echo(click.style(f"  {what}: {why}", fg="red"))
        sys.exit(1)


@main.command("fetch-fastq")
@click.option("--study", "study_id", required=True, help="Registered study whose FASTQ to stage.")
@click.option("--manifest", default=None, type=click.Path(exists=True, dir_okay=False),
              help="Default: data/studies/<study>/fastq_manifest.tsv.")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Default: $AREE_RAW/<study>, else data/raw/<study>.")
@click.option("--run", "runs", multiple=True, help="Only these run accessions (repeatable).")
@click.option("--jobs", default=2, show_default=True, help="Files downloaded at once.")
@click.option("--dry-run", is_flag=True, help="Show what would be downloaded and the free space; download nothing.")
@click.option("--ignore-space", is_flag=True, help="Download even if free space looks short.")
@click.option("--source", type=click.Choice(["auto", "mirror", "ena"]), default="auto", show_default=True,
              help="auto: the gannet mirror where it has a file, ENA otherwise; mirror: refuse unless every "
                   "file is mirrored; ena: ENA only.")
@click.option("--accession", default=None,
              help="BioProject whose mirror to use (default: ena_provenance.json's, else the study YAML's).")
@click.option("--mirror-url", default=None,
              help="Mirror folder URL (default: config/data_host.yaml url_base + /raw/<ACCESSION>).")
def fetch_fastq_cmd(study_id, manifest, dest, runs, jobs, dry_run, ignore_space, source, accession, mirror_url):
    """Stage a study's FASTQ from its manifest, resuming and MD5-verifying every file.

    Files already on the gannet mirror (aree mirror-fastq) are copied from there
    and checked against the mirror ledger's MD5; the rest, and any mirror copy
    that fails, come from ENA. Verified files are recorded in
    data/studies/<study>/fastq_staged.tsv. See docs/fastq_mirror.md.
    """
    from common import load_yaml
    from intake.fastq_mirror import LEDGER_NAME, load_data_host, study_accession
    from intake.fastq_stage import (
        FastqError,
        apply_mirror,
        fetch_all,
        load_ledger,
        plan,
        read_manifest,
        record_staged,
    )

    repo = REPO_ROOT
    study_dir = repo / "data" / "studies" / study_id
    manifest_path = Path(manifest) if manifest else study_dir / "fastq_manifest.tsv"
    if not manifest_path.exists():
        raise click.ClickException(f"{manifest_path} is missing; run aree fetch-samplesheet first.")
    raw = os.environ.get("AREE_RAW")
    target = Path(dest) if dest else (Path(raw) if raw else repo / "data" / "raw") / study_id
    try:
        files = read_manifest(manifest_path, list(runs) or None)
    except FastqError as exc:
        raise click.ClickException(str(exc)) from None

    if source != "ena":
        prov = manifest_path.parent / "ena_provenance.json"
        if accession is None and prov.exists():
            accession = json.loads(prov.read_text()).get("bioproject")
        study_yaml = repo / "registry" / "studies" / f"{study_id}.yaml"
        if accession is None and study_yaml.exists():
            accession = study_accession(load_yaml(study_yaml) or {})
        if mirror_url is None and accession:
            try:
                base = load_data_host(repo).get("url_base")
            except FileNotFoundError:
                base = None
            mirror_url = f"{base.rstrip('/')}/raw/{accession}" if base else None
        if mirror_url is None:
            if source == "mirror":
                raise click.ClickException("no mirror to use: pass --accession or --mirror-url.")
            click.echo("No mirror location known (no accession); using ENA.")
        else:
            try:
                ledger = load_ledger(f"{mirror_url}/{LEDGER_NAME}")
            except (OSError, ValueError) as exc:
                if source == "mirror":
                    raise click.ClickException(f"could not read the mirror ledger: {exc}") from None
                click.echo(click.style(f"Could not read the mirror ledger ({exc}); using ENA.", fg="yellow"))
                ledger = None
            files, counts = apply_mirror(files, ledger, mirror_url)
            click.echo(f"Mirror {mirror_url}: {counts['mirror']} file(s) from the mirror, "
                       f"{counts['not_mirrored']} not mirrored, {counts['stale']} stale (ENA has changed them)")
            if source == "mirror" and counts["mirror"] < len(files):
                raise click.ClickException(f"{len(files) - counts['mirror']} file(s) are not usable from the "
                                           "mirror; use --source auto to take them from ENA.")

    p = plan(files, target)
    gb = 1e9
    click.echo(f"{study_id}: {p['files']} files, {p['total_bytes'] / gb:.1f} GB -> {target}")
    click.echo(f"  verified already : {p['staged']}")
    click.echo(f"  to download      : {len(p['todo'])} ({p['remaining_bytes'] / gb:.1f} GB left)")
    click.echo(f"  free space       : {p['free_bytes'] / gb:.1f} GB")
    short = p["remaining_bytes"] * 1.02 > p["free_bytes"]
    if short:
        click.echo(click.style("  Not enough free space for what is left.", fg="red"))
    if dry_run:
        return
    if short and not ignore_space:
        raise click.ClickException("not enough free space; free some or pass --ignore-space.")

    try:
        result = fetch_all(files, target, jobs=jobs, log=click.echo)
    except FastqError as exc:
        raise click.ClickException(str(exc)) from None
    # Beside the manifest, so a --manifest outside the repo never writes into it.
    record = manifest_path.parent / "fastq_staged.tsv"
    record_staged(files, target, record)
    click.echo(f"\n{result['downloaded']} downloaded, {result['skipped']} already verified, "
               f"{len(result['failed'])} failed. Recorded in {record}.")
    if result["failed"]:
        click.echo(click.style("Re-run the same command to resume the failed files.", fg="yellow"))
        sys.exit(1)


@main.command("intake-supplementary")
@click.argument("config", type=click.Path(exists=True))
@click.option("--check", is_flag=True,
              help="Regenerate into a temporary directory and verify against the committed "
                   "files and provenance, without modifying the repository.")
def intake_supplementary_cmd(config, check):
    """Convert a published supplementary table into AREE result files.

    CONFIG is an intake YAML (see data/studies/HESSER2024_VCOR/intake.yaml).
    Reshaping is mechanical only: no statistic is ever imputed, and identifiers
    are preserved verbatim for `harmonize` to resolve.
    """
    try:
        report = run_intake(config, check=check)
    except IntakeError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)

    for conv in report["conversions"]:
        absent = ", ".join(conv["columns_absent_from_source"]) or "none"
        click.echo(
            f"  {conv['output_file']}: {conv['rows_written']} rows "
            f"(dropped {conv['rows_dropped_missing_id_or_effect']} blank, "
            f"{conv['rows_dropped_non_numeric']} non-numeric); "
            f"not reported by source: {absent}"
        )

    if check:
        if report["mismatches"]:
            click.echo(click.style(
                f"\n{report['study_id']}: intake is NOT reproducible from the committed source.",
                fg="red",
            ))
            for m in report["mismatches"]:
                click.echo(click.style(f"  - {m}", fg="red"))
            sys.exit(1)
        click.echo(click.style(
            f"\n{report['study_id']}: committed result files reproduce exactly from the "
            "committed source.", fg="green",
        ))
        return

    click.echo(click.style(f"\nWrote {report['provenance_file']}", fg="green"))


@main.command("harmonize")
@click.option("--study", "study_id", required=True, help="Registered study_id.")
@click.option("--input", "input_path", required=False, type=click.Path(exists=True),
              help="Processed results file to harmonize. If omitted, harmonizes every comparison in the study.")
@click.option("--comparison", "comparison_id", default=None,
              help="comparison_id the --input file belongs to. Required when the filename "
                   "does not match a declared results_file, e.g. for workflow output.")
@click.option("--date", "date_generated", default=None, help="Override date_generated (ISO 8601). Defaults to today.")
def harmonize_cmd(study_id, input_path, comparison_id, date_generated):
    """Harmonize a processed study result table (or an entire study) into the shared evidence table."""
    date_generated = date_generated or _today()
    try:
        if input_path:
            df = harmonize_processed_table(
                study_id, input_path, date_generated=date_generated, comparison_id=comparison_id
            )
        else:
            df = harmonize_study(study_id, date_generated=date_generated)
    except (FileNotFoundError, ValueError) as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    click.echo(click.style(f"Harmonized {len(df)} evidence records for {study_id}", fg="green"))
    click.echo("Evidence table: reports/evidence/evidence_table.tsv")


@main.command("meta-analyze")
@click.option("--phenotype", default=None, help="Phenotype ontology term id to filter on (default: all).")
@click.option("--feature-type", default=None, help="Feature type to filter on, e.g. gene, protein (default: all).")
@click.option("--level", type=click.Choice(["gene", "orthogroup"]), default="gene", show_default=True,
              help="gene: pool within each species. orthogroup: pool species' gene-level estimates "
                   "across species through orthogroups (single-copy orthogroups only by default).")
@click.option("--include-multi-copy", is_flag=True,
              help="With --level orthogroup, also pool multi-copy orthogroups where each species has "
                   "evidence for exactly one gene. Off by default: paralogs are not like for like.")
def meta_analyze_cmd(phenotype, feature_type, level, include_multi_copy):
    """Run a random-effects meta-analysis over the harmonized evidence table."""
    if level == "orthogroup":
        from meta_analysis.run import write_orthogroup_meta_analysis

        try:
            result, _species, summary, out_path = write_orthogroup_meta_analysis(
                phenotype, feature_type, include_multi_copy=include_multi_copy)
        except (FileNotFoundError, ValueError) as exc:
            click.echo(click.style(str(exc), fg="red"))
            sys.exit(1)
        click.echo(f"Orthogroup groups seen: {summary['orthogroup_groups']}; pooled across species: "
                   f"{summary['pooled']}; one species only: {summary['single_species']}; set aside: "
                   f"{summary['multi_copy_excluded']} multi-copy, {summary['paralogs_in_species_excluded']} "
                   f"with paralogs in one species, {summary['not_in_active_run_excluded']} not in the "
                   "active orthogroup run.")
        if len(result) == 0:
            click.echo("No orthogroup has gene-level estimates from two or more species.")
            return
        click.echo(tabulate(
            result[["orthogroup_id", "copy_class", "phenotype", "n_species", "k_studies_by_species",
                    "pooled_effect", "p_value", "adjusted_p_value", "i_squared_between_species",
                    "meets_replication_gate"]].head(20),
            headers="keys", showindex=False, floatfmt=".3g",
        ))
        click.echo(f"\nFull results ({len(result)} rows) written to {out_path}; per-species "
                   "estimates beside it. meets_replication_gate: at least two species each with k >= 2.")
        return
    try:
        result, out_path = write_meta_analysis(phenotype, feature_type)
    except FileNotFoundError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    if len(result) == 0:
        click.echo("No poolable evidence found for the given filters.")
        return
    click.echo(tabulate(
        result[["feature_id_standardized", "phenotype", "feature_type", "k_studies", "pooled_effect",
                "p_value", "adjusted_p_value", "n_tests_in_family", "i_squared"]].head(20),
        headers="keys", showindex=False, floatfmt=".3g",
    ))
    click.echo(f"\nFull results ({len(result)} rows) written to {out_path}")
    click.echo("adjusted_p_value is Benjamini-Hochberg within each phenotype / feature-type / "
               "origin / species family (n_tests_in_family).")


@main.command("build-evidence-cards")
@click.option("--phenotype", default=None, help="Phenotype ontology term id to filter on (default: all).")
@click.option("--feature-type", default=None, help="Feature type to filter on (default: all).")
@click.option("--max-adjusted-p", default=DEFAULT_MAX_ADJUSTED_P, show_default=True, type=float,
              help="Render a card only for candidates whose BH-adjusted pooled p, or at least one "
                   "contributing study's adjusted p, is at or below this value. Every candidate is "
                   "still listed in reports/evidence_cards/candidates.tsv.")
@click.option("--all-cards", is_flag=True,
              help="Render a card for every candidate regardless of significance. On a genome-wide "
                   "pool this means tens of thousands of files.")
def build_evidence_cards_cmd(phenotype, feature_type, max_adjusted_p, all_cards):
    """Rank candidate biomarkers and write evidence cards under reports/evidence_cards/."""
    report = build_evidence_cards_report(
        phenotype=phenotype, feature_type=feature_type,
        max_adjusted_p=max_adjusted_p, all_cards=all_cards,
    )
    if report.n_candidates == 0:
        click.echo("No candidates found for the given filters. Run `aree meta-analyze` first if needed.")
        return
    index = report.index
    click.echo(click.style(
        f"Ranked {report.n_candidates} candidates ({report.candidates_path}); "
        f"Wrote {len(index)} evidence cards to {report.candidates_path.parent}/", fg="green",
    ))
    if report.n_stale_removed:
        click.echo(f"  removed {report.n_stale_removed} cards left by an earlier build")
    if not all_cards:
        click.echo(f"  cards rendered for candidates with adjusted p <= {max_adjusted_p} "
                   "(pooled, or in any contributing study); pass --all-cards to render every candidate")
    tiers = {}
    for row in index:
        tiers[row["tier"]] = tiers.get(row["tier"], 0) + 1
    for tier in TIER_ORDER:
        if tier in tiers:
            click.echo(f"  {tier}: {tiers[tier]}")


@main.command("build-cross-species-cards")
@click.option("--phenotype", default=None, help="Phenotype ontology term id to filter on (default: all).")
@click.option("--feature-type", default=None, help="Feature type to filter on (default: all).")
@click.option("--max-adjusted-p", default=DEFAULT_MAX_ADJUSTED_P, show_default=True, type=float,
              help="Render a card only when the pooled cross-species adjusted p, or any one species' "
                   "gene-level adjusted p, is at or below this value. Every row is still listed in "
                   "reports/evidence_cards/cross_species/candidates.tsv.")
@click.option("--all-cards", is_flag=True, help="Render a card for every orthogroup row.")
@click.option("--include-multi-copy", is_flag=True,
              help="Also pool multi-copy orthogroups where each species has evidence for exactly one gene.")
def build_cross_species_cards_cmd(phenotype, feature_type, max_adjusted_p, all_cards, include_multi_copy):
    """Tier orthogroup-level (cross-species) results and write cross-species evidence cards."""
    from reporting.cross_species_cards import TIER_ORDER as CROSS_TIERS
    from reporting.cross_species_cards import build_cross_species_cards_report

    try:
        report = build_cross_species_cards_report(
            phenotype=phenotype, feature_type=feature_type, max_adjusted_p=max_adjusted_p,
            all_cards=all_cards, include_multi_copy=include_multi_copy)
    except (FileNotFoundError, ValueError) as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    if report.n_candidates == 0:
        click.echo("No orthogroup has gene-level estimates from two or more species, so there are no "
                   "cross-species candidates. Harmonize a study of a second species first.")
        return
    click.echo(click.style(
        f"Tiered {report.n_candidates} cross-species rows ({report.candidates_path}); "
        f"wrote {len(report.index)} cards to {report.candidates_path.parent}/", fg="green"))
    if report.n_stale_removed:
        click.echo(f"  removed {report.n_stale_removed} cards left by an earlier build")
    counts = {}
    for row in report.index:
        counts[row["tier"]] = counts.get(row["tier"], 0) + 1
    for tier in CROSS_TIERS:
        if tier in counts:
            click.echo(f"  {tier}: {counts[tier]}")


@main.command("top-candidates")
@click.option("--n", "n", default=10, show_default=True, type=int,
              help="Number of top-ranked candidates to show per phenotype.")
@click.option("--candidates", "candidates_path", default=DEFAULT_CANDIDATES_PATH, show_default=True,
              type=click.Path(exists=True, path_type=Path),
              help="Path to a ranked candidates.tsv (from `aree build-evidence-cards`).")
@click.option("--out", "out_path", default=DEFAULT_OUT_PATH, show_default=True, type=click.Path(path_type=Path),
              help="Where to write the Markdown summary.")
@click.option("--include-simulated", is_flag=True,
              help="Also rank candidates from the simulated demo studies (left out by default).")
def top_candidates_cmd(n, candidates_path, out_path, include_simulated):
    """Summarize the top-N ranked candidates per phenotype from an existing candidates.tsv."""
    try:
        out = build_top_candidates_summary(n=n, candidates_path=candidates_path, out_path=out_path,
                                           include_simulated=include_simulated)
    except FileNotFoundError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    click.echo(click.style(f"Wrote top-{n}-per-phenotype summary to {out}", fg="green"))


@main.command("build-dashboard")
@click.option("--out", "out_path", default=DEFAULT_DASHBOARD_PATH, show_default=True,
              type=click.Path(path_type=Path), help="Where to write the dashboard JSON.")
@click.option("--include-simulated", is_flag=True,
              help="Also show the simulated demo studies and their evidence (left out by default).")
def build_dashboard_cmd(out_path, include_simulated):
    """Summarize registry, pipeline, and findings state into docs/dashboard/data.json.

    Reads whatever the pipeline has produced so far; missing outputs are reported
    as missing on the page rather than hidden. `quarto render docs` then renders
    docs/index.qmd (the site home page) from it.
    """
    data = build_dashboard_data(out_path, include_simulated=include_simulated)
    present = data["artifacts_present"]
    missing = [k for k, v in present.items() if not v]
    k = data["kpis"]
    click.echo(
        f"{k['n_studies_real']} real + {k['n_studies_simulated']} simulated studies, "
        f"{k['n_evidence_records_real']} real evidence records, "
        f"{k['n_candidates_real_high_priority']} real high-priority candidates"
    )
    if missing:
        click.echo(click.style(f"Pipeline outputs not found: {', '.join(missing)} "
                               "(run `make demo` to populate them)", fg="yellow"))
    click.echo(click.style(f"Wrote dashboard data to {out_path}", fg="green"))


@main.command("export-site-data")
@click.option("--out", "out_dir", default=None, type=click.Path(path_type=Path),
              help="Directory for the Parquet tables (default: docs/explore/data).")
@click.option("--include-simulated", is_flag=True,
              help="Also export the simulated demo studies and their evidence (left out by default).")
def export_site_data_cmd(out_dir, include_simulated):
    """Export evidence, candidates and studies as Parquet for the site's Explore page.

    docs/explore.qmd queries them with DuckDB-WASM in the browser. Needs pyarrow
    (pip install -e ".[site]").
    """
    from query.site_export import DEFAULT_OUT_DIR, export_site_data

    out_dir = out_dir or DEFAULT_OUT_DIR
    meta = export_site_data(out_dir, include_simulated=include_simulated)
    for name, table in meta["tables"].items():
        click.echo(f"{name}: {table['total']} rows ({table['real']} real, {table['simulated']} simulated)")
    missing = [k for k, v in meta["artifacts"].items() if not v["present"]]
    if missing:
        click.echo(click.style(f"Pipeline outputs not found: {', '.join(missing)} "
                               "(run `make demo` to populate them)", fg="yellow"))
    click.echo(click.style(f"Wrote site data to {out_dir}", fg="green"))


@main.command("fetch-site-data")
@click.option("--dest", default=None, type=click.Path(path_type=Path),
              help="Directory for the tables (default: docs/explore/data).")
@click.option("--url", "base_url", default=None,
              help="Where the tables are published (default: the AREE site).")
def fetch_site_data_cmd(dest, base_url):
    """Download the published evidence, candidates, studies and evidence cards.

    Lets `aree mcp --data-dir` answer from the public site's data without
    running the pipeline. Needs no extra packages.
    """
    from query.site_export import DEFAULT_OUT_DIR, PUBLISHED_DATA_URL, fetch_site_data

    dest = dest or DEFAULT_OUT_DIR
    meta = fetch_site_data(dest, base_url or PUBLISHED_DATA_URL)
    for name, table in meta["tables"].items():
        click.echo(f"{name}: {table['total']} rows ({table['real']} real, {table['simulated']} simulated)")
    if "cards" in meta:
        click.echo(f"cards: {meta['cards']['total']} evidence cards")
    else:
        click.echo(click.style("The published data has no evidence cards yet; "
                               "get_evidence_card will report them as missing.", fg="yellow"))
    click.echo(click.style(f"Published {meta['generated']}; saved to {dest}", fg="green"))


@main.command("mcp")
@click.option("--transport", type=click.Choice(["stdio", "streamable-http"]), default="stdio",
              show_default=True, help="stdio for desktop clients; streamable-http to serve over HTTP.")
@click.option("--data-dir", default=None, type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Answer from published Parquet tables (aree fetch-site-data) instead of reports/.")
def mcp_cmd(transport, data_dir):
    """Serve AREE's studies, evidence and candidates to MCP clients (e.g. Claude).

    Read-only. Needs the mcp extra (Python >= 3.10): pip install -e ".[mcp]".
    See docs/querying_aree.md for client setup.
    """
    from query.mcp_server import run

    run(transport, data_dir)


@main.command("chat-serve")
@click.option("--host", default="127.0.0.1", show_default=True)
@click.option("--port", default=8000, show_default=True, type=int)
@click.option("--data-dir", default=None, type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Answer from published Parquet tables (aree fetch-site-data) instead of reports/.")
def chat_serve_cmd(host, port, data_dir):
    """Run the Ask AREE chat service locally (docs/ask_aree.md).

    Needs the chat extra (Python >= 3.10): pip install -e ".[chat]", and an
    Anthropic API key in ANTHROPIC_API_KEY. Other settings are AREE_CHAT_*
    environment variables; local pages (localhost) may call it.
    """
    import logging

    import uvicorn

    from chat.server import Settings, create_app

    logging.basicConfig(level=logging.INFO, format="%(message)s")
    settings = Settings.from_env()
    settings.allow_localhost = True
    if data_dir:
        settings.data_dir = data_dir
    if not os.environ.get("ANTHROPIC_API_KEY"):
        click.echo(click.style("ANTHROPIC_API_KEY is not set: questions will fail unless the "
                               "Anthropic SDK finds other credentials (e.g. `ant auth login`).", fg="yellow"))
    click.echo(f"Ask AREE on http://{host}:{port} (model {settings.model}, "
               f"data {settings.data_dir or 'reports/'}, budget ${settings.daily_budget_usd:.2f}/day)")
    uvicorn.run(create_app(settings), host=host, port=port)


@main.command("fetch-reference")
@click.option("--assembly", "assembly", required=True,
              help="Registered assembly: assembly_id or accession, e.g. GCF_965363235.1.")
@click.option("--dest", default=None, type=click.Path(),
              help="Bundle directory. Defaults to data/reference/<ACCESSION> (often a symlink "
                   "to external storage; see docs/reference_bundles.md).")
@click.option("--genome", "with_genome", is_flag=True,
              help="Also fetch the genome FASTA (genomic.fna), needed for methylation.")
@click.option("--proteins", "with_proteins", is_flag=True,
              help="Also fetch the RefSeq proteins and feature table and write primary_proteins.faa "
                   "(one protein per gene), the input to `aree build-orthogroups`.")
@click.option("--plan", "plan_only", is_flag=True,
              help="Only resolve the NCBI folder and checksums; download no sequence data.")
@click.option("--check", "check_only", is_flag=True,
              help="Verify an existing bundle against its reference_provenance.json.")
def fetch_reference_cmd(assembly, dest, with_genome, with_proteins, plan_only, check_only):
    """Fetch a reference bundle (transcriptome, GTF, tx2gene) for raw reanalysis.

    RefSeq (GCF_) assemblies use NCBI's RefSeq transcriptome; GenBank (GCA_)
    assemblies registered with their authors' annotation and a GFF-route
    crosswalk use NCBI's rna_from_genomic transcripts keyed by locus tag.
    Every file is checked against NCBI's MD5s and recorded with SHA-256 in
    reference_provenance.json, along with whether the GTF's annotation release
    matches the registry and how many of its genes the species' crosswalk knows.
    """
    from intake.reference_bundle import (
        ReferenceBundleError,
        check_bundle,
        default_bundle_dir,
        fetch_bundle,
        plan_bundle,
    )

    try:
        if check_only:
            from common import resolve_assembly

            record = resolve_assembly(assembly)
            if record is None:
                raise ReferenceBundleError(f"{assembly!r} is not a registered assembly")
            target = Path(dest) if dest else default_bundle_dir(record["ncbi_assembly_accession"])
            problems = check_bundle(target)
            for problem in problems:
                click.echo(click.style(f"  - {problem}", fg="red"))
            click.echo(click.style(f"FAIL: {target}", fg="red") if problems
                       else click.style(f"OK: {target}", fg="green"))
            sys.exit(1 if problems else 0)

        if plan_only:
            plan = plan_bundle(assembly, with_genome=with_genome, with_proteins=with_proteins)
            click.echo(f"{plan['assembly']['assembly_id']}: {plan['base_url']}")
            for f in plan["files"]:
                click.echo(f"  {f['remote']}  md5 {f['ncbi_md5']}  -> {f['local']}")
            return

        prov = fetch_bundle(assembly, dest=Path(dest) if dest else None, with_genome=with_genome,
                            with_proteins=with_proteins)
    except (ReferenceBundleError, OSError) as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)

    click.echo(click.style(f"Bundle {prov['bundle']} for {prov['assembly_id']} ({prov['species']})",
                           fg="green"))
    click.echo(f"  route: {prov.get('route', 'refseq')}")
    click.echo(f"  tx2gene: {prov['tx2gene']['transcripts']} transcripts, "
               f"{prov['tx2gene']['genes']} genes")
    cov = prov["crosswalk_coverage"]
    if cov.get("checked"):
        colour = "green" if cov["pct"] >= 99 else "yellow"
        click.echo(click.style(f"  genes in {cov['crosswalk']}: {cov['found_in_crosswalk']} "
                               f"({cov['pct']}%)", fg=colour))
    else:
        click.echo(click.style("  no crosswalk registered for this assembly; gene IDs unchecked",
                               fg="yellow"))
    if prov.get("primary_proteome"):
        pp = prov["primary_proteome"]
        click.echo(f"  primary proteome: {pp['genes']} genes (one protein each)"
                   + (f", {pp['crosswalk_coverage']['pct']}% in the crosswalk"
                      if pp["crosswalk_coverage"].get("checked") else ""))
    if not prov["annotation_release_matches_registry"] and prov.get("route") == "genbank":
        click.echo(click.style(
            f"  WARNING: GTF genome-build-accession {prov['gtf_header'].get('genome-build-accession')!r} "
            f"does not name the registered assembly {prov['ncbi_assembly_accession']!r}.", fg="red"))
        sys.exit(1)
    if not prov["annotation_release_matches_registry"]:
        click.echo(click.style(
            f"  WARNING: GTF annotation-source {prov['gtf_header'].get('annotation-source')!r} "
            f"does not name the registered release {prov['registered_annotation_release']!r}. "
            "Update genome_assemblies.yaml (and rebuild the crosswalk) before using it.",
            fg="red"))
        sys.exit(1)


@main.command("build-orthogroups")
@click.option("--orthofinder", "orthofinder_bin", default="orthofinder", show_default=True,
              help="OrthoFinder executable; its directory is put first on PATH so its DIAMOND and "
                   "MCL are used (e.g. ~/miniforge3/envs/orthofinder/bin/orthofinder).")
@click.option("--threads", default=4, show_default=True, type=int, help="OrthoFinder -t and -a.")
@click.option("--run-id", default=None,
              help="Name of the run directory (default: orthofinder<version>_<date>).")
@click.option("--work-dir", default=None, type=click.Path(),
              help="Where proteomes are staged and OrthoFinder writes its intermediates "
                   "(default: data/reference/orthogroups/_work/<run_id>, gitignored).")
@click.option("--from-results", "from_results", default=None, type=click.Path(exists=True, file_okay=False),
              help="Read an existing OrthoFinder Results_* directory instead of running OrthoFinder.")
@click.option("--activate", is_flag=True,
              help="Make this run the one harmonization attaches to evidence (active.yaml).")
def build_orthogroups_cmd(orthofinder_bin, threads, run_id, work_dir, from_results, activate):
    """Infer orthogroups across every species with a crosswalk (OrthoFinder on RefSeq proteomes).

    Needs each species' primary proteome: `aree fetch-reference --assembly <acc> --proteins`.
    Writes data/reference/orthogroups/<run_id>/ (gene_orthogroups.tsv, orthogroups.tsv,
    provenance.json). See src/mappings/orthogroups.py.
    """
    from datetime import date as _date

    from mappings import orthogroups as og

    try:
        version = og.orthofinder_version(orthofinder_bin)
        run_id = run_id or f"orthofinder{version.split()[-1]}_{_date.today().isoformat()}"
        work = Path(work_dir) if work_dir else og.ORTHOGROUPS_DIR / "_work" / run_id
        species = og.run_species()
        staged = og.stage_proteomes(species, work / "proteomes")
        click.echo(f"Staged {len(staged)} proteomes: "
                   + ", ".join(f"{s['slug']} ({s['proteins']})" for s in staged))
        if from_results:
            results, command = Path(from_results), None
        else:
            click.echo(f"Running {version} with {threads} threads (hours for this many proteomes)...")
            results, command = og.run_orthofinder(work / "proteomes", orthofinder_bin, threads)
        slug_taxid = {s["slug"]: s["ncbi_taxid"] for s in staged}
        rows = og.parse_orthogroups(results, slug_taxid)
        summary = og.summarize(rows, [s["ncbi_taxid"] for s in staged])
        prov = og.write_run(og.ORTHOGROUPS_DIR / run_id, rows, summary, staged, version=version,
                            command=command, results_dir=results)
    except og.OrthogroupError as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)

    click.echo(click.style(f"Wrote {og.ORTHOGROUPS_DIR / run_id}", fg="green"))
    click.echo(f"  orthogroups: {prov['orthogroups']['total']} "
               + ", ".join(f"{k} {v}" for k, v in prov["orthogroups"]["by_copy_class"].items()))
    for slug, a in prov["per_species"].items():
        click.echo(f"  {slug:7} {a['in_multi_species_orthogroups']}/{a['genes']} genes in "
                   "orthogroups shared with another species")
    if activate:
        og.activate(run_id)
        click.echo(f"Active orthogroup run: {run_id}")


@main.command("build-crosswalk")
@click.option("--taxid", default=29159, show_default=True, type=int,
              help="NCBI taxonomy id to build the crosswalk for. Must be a registered species.")
@click.option("--slug", default=None,
              help="Output filename prefix, e.g. 'mgigas' -> mgigas_gene_id_crosswalk.tsv. "
                   "Defaults to 'mgigas' for the Pacific oyster; required for any other species.")
@click.option("--organism", default=None,
              help="Human-readable organism label recorded in provenance. "
                   "Defaults to the species vocabulary's name, synonyms and label.")
@click.option("--assembly", default=None,
              help="Reference annotation recorded in provenance (and on every evidence record "
                   "as identifier_annotation_release). Defaults to the species' NCBI reference "
                   "assembly in data/reference/genome_assemblies.yaml.")
@click.option("--gene-info", "gene_info", default=None, type=click.Path(exists=True),
              help="Pre-downloaded taxid-filtered NCBI gene_info TSV.")
@click.option("--uniprot", default=None, type=click.Path(exists=True),
              help="Pre-downloaded UniProt TSV export.")
@click.option("--download", is_flag=True, help="Force re-download of reference sources.")
@click.option("--from-gff", "from_gff", default=None, type=click.Path(exists=True, path_type=Path),
              help="GFF route (WP7), for a genome with no NCBI Gene records: the authors' GFF3.")
@click.option("--proteins", "proteins", default=None, type=click.Path(exists=True, path_type=Path),
              help="GFF route: the authors' protein FASTA (headers = protein, mRNA or gene IDs).")
@click.option("--uniprot-fasta", "uniprot_fasta", default=None, type=click.Path(exists=True, path_type=Path),
              help="GFF route: UniProtKB FASTA to search (e.g. uniprot_sprot.fasta.gz of one release).")
@click.option("--uniprot-release", default=None,
              help="GFF route: the UniProtKB release searched, as its reldate.txt states it.")
@click.option("--uniprot-url", default=None, help="GFF route: where the UniProtKB FASTA was downloaded from.")
@click.option("--diamond", default="diamond", show_default=True, help="GFF route: DIAMOND executable.")
@click.option("--threads", default=4, show_default=True, type=int, help="GFF route: DIAMOND threads.")
@click.option("--hits", "hits", default=None, type=click.Path(exists=True, path_type=Path),
              help="GFF route: reuse a DIAMOND hits table (outfmt 6 in the builder's field order) "
                   "instead of running DIAMOND; thresholds are re-applied.")
@click.option("--workdir", default=None, type=click.Path(path_type=Path),
              help="GFF route: where the query FASTA, DIAMOND database and hits go "
                   "(default: data/reference/crosswalk/_sources/<slug>_gff/).")
def build_crosswalk_cmd(taxid, slug, organism, assembly, gene_info, uniprot, download, from_gff, proteins,
                        uniprot_fasta, uniprot_release, uniprot_url, diamond, threads, hits, workdir):
    """Build a real identifier crosswalk from NCBI Gene and UniProtKB, or from a GFF.

    NCBI route (default): downloads reference data from public sources (~230 MB
    streamed from NCBI) and writes a crosswalk plus a JSON provenance sidecar to
    data/reference/crosswalk/.

    GFF route (--from-gff, WP7): for a genome NCBI has not annotated. Genes come
    from the authors' GFF3, anchored on their gene IDs; UniProt accessions come
    from a recorded DIAMOND blastp search with explicit thresholds, so a UniProt
    lookup resolves 'inferred'. See docs/identifier_mapping.md.

    The species and its assembly must already be registered (see
    docs/adding_a_species.md), so that provenance names the right annotation.
    """
    from common import load_assemblies, load_vocab
    from harmonize.identifiers import crosswalk_taxid
    from mappings.build_crosswalk import CROSSWALK_DIR

    def fail(message):
        click.echo(click.style(message, fg="red"))
        sys.exit(1)

    term = next((t for t in load_vocab("species").values() if t["ncbi_taxid"] == taxid), None)
    if term is None:
        fail(f"taxid {taxid} is not in registry/controlled_vocabularies/species.yaml; "
             "register the species first (docs/adding_a_species.md).")
    if from_gff is not None:
        _build_gff_crosswalk(term, taxid, slug, organism, assembly, from_gff, proteins, uniprot_fasta,
                             uniprot_release, uniprot_url, diamond, threads, hits, workdir, fail)
        return
    reference = [a for a in load_assemblies().values()
                 if a.get("ncbi_taxid") == taxid and a.get("is_ncbi_reference")]
    if assembly is None:
        if not reference:
            fail(f"no NCBI reference assembly for taxid {taxid} in "
                 "data/reference/genome_assemblies.yaml; register it, or pass --assembly.")
        ref = reference[0]
        assembly = (f"{ref['ncbi_assembly_accession']} ({ref['assembly_id']}), "
                    f"annotation release {ref.get('annotation_release')}")
    if organism is None:
        synonyms = term.get("accepted_synonyms") or []
        organism = term["scientific_name"]
        if synonyms:
            organism += f" ({', '.join(synonyms)})"
        organism += f", {term['label']}"
    if slug is None:
        if taxid != 29159:
            fail("--slug is required for any species other than the Pacific oyster, "
                 "so its crosswalk cannot overwrite another species' file.")
        slug = "mgigas"

    # Never overwrite a crosswalk built for a different species.
    existing = CROSSWALK_DIR / f"{slug}_gene_id_crosswalk.tsv"
    if existing.exists():
        existing_taxid = crosswalk_taxid(existing)
        if existing_taxid is not None and existing_taxid != taxid:
            fail(f"{existing} was built for taxid {existing_taxid}; choose a different --slug "
                 f"for taxid {taxid}.")

    from mappings.build_crosswalk import build

    try:
        path = build(taxid=taxid, organism=organism, assembly=assembly, gene_info_path=gene_info,
                     uniprot_path=uniprot, download=download, slug=slug)
    except (RuntimeError, ValueError, FileNotFoundError) as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)

    prov = path.with_suffix("").with_suffix(".provenance.json")
    click.echo(click.style(f"Wrote {path}", fg="green"))
    click.echo(f"Provenance: {prov}")
    click.echo("")
    try:
        shown = path.relative_to(REPO_ROOT)
    except ValueError:
        shown = path
    click.echo("Real studies resolve against it once it is registered for this species'")
    click.echo("assemblies in data/reference/genome_assemblies.yaml:")
    click.echo(click.style(f"  identifier_crosswalk: \"{shown}\"", fg="cyan"))



def _build_gff_crosswalk(term, taxid, slug, organism, assembly, gff, proteins, uniprot_fasta, uniprot_release,
                         uniprot_url, diamond, threads, hits, workdir, fail):
    """The GFF route of `aree build-crosswalk` (WP7)."""
    from common import assembly_crosswalk_path, load_assemblies
    from harmonize.identifiers import crosswalk_taxid
    from mappings.build_crosswalk import CROSSWALK_DIR, SOURCES_DIR
    from mappings.gff_crosswalk import build as build_gff

    if slug is None:
        fail("--slug is required with --from-gff.")
    missing = [n for n, v in (("--proteins", proteins), ("--uniprot-fasta", uniprot_fasta),
                              ("--uniprot-release", uniprot_release)) if v is None]
    if missing:
        fail(f"--from-gff also needs {', '.join(missing)}.")
    out_path = CROSSWALK_DIR / f"{slug}_gene_id_crosswalk.tsv"
    if out_path.exists() and crosswalk_taxid(out_path) not in (None, taxid):
        fail(f"{out_path} was built for taxid {crosswalk_taxid(out_path)}; choose a different --slug.")
    if assembly is None:
        records = [a for a in load_assemblies().values() if a.get("ncbi_taxid") == taxid
                   and assembly_crosswalk_path(a) == out_path]
        if not records:
            fail(f"no assembly of taxid {taxid} in data/reference/genome_assemblies.yaml registers "
                 f"identifier_crosswalk {out_path.relative_to(REPO_ROOT)}; register it, or pass --assembly.")
        rec = records[0]
        assembly = (f"{rec['ncbi_assembly_accession']} ({rec['assembly_id']}), "
                    f"{rec.get('annotation_release')}, {rec.get('annotation_release_date')}")
    if organism is None:
        organism = f"{term['scientific_name']}, {term['label']}"
    try:
        path = build_gff(gff=gff, proteins=proteins, uniprot_fasta=uniprot_fasta, uniprot_release=uniprot_release,
                         uniprot_url=uniprot_url, taxid=taxid, organism=organism, annotation=assembly,
                         out_dir=CROSSWALK_DIR, slug=slug, workdir=workdir or SOURCES_DIR / f"{slug}_gff",
                         diamond=diamond, threads=threads, hits_path=hits)
    except (ValueError, FileNotFoundError) as exc:
        fail(str(exc))
    prov = json.loads(path.with_name(f"{path.stem}.provenance.json").read_text())
    cov = prov["coverage"]
    click.echo(click.style(f"Wrote {path}", fg="green"))
    click.echo(f"{cov['genes_total']} genes; {cov['genes_with_protein']['n']} with a protein; "
               f"{cov['with_uniprot_accession']['n']} with a UniProt hit "
               f"({cov['with_uniprot_accession']['pct_of_genes_with_protein']}% of genes with a protein).")
    agree = cov["author_uniprot_agreement"]
    if agree["genes_with_both"]:
        click.echo(f"The authors' own UniProt assignment is among our hits for {agree['pct']}% of the "
                   f"{agree['genes_with_both']} genes that have both.")


@main.command("build-metabolite-links")
@click.option("--taxid", default=29159, show_default=True, type=int,
              help="NCBI taxid; must have a KEGG organism code in mappings.build_metabolite_links.")
@click.option("--offline", is_flag=True,
              help="Rebuild only from cached KEGG responses in data/mappings/_sources/kegg/.")
def build_metabolite_links_cmd(taxid, offline):
    """Build the real metabolite -> enzyme / transporter gene link table from KEGG.

    Queries KEGG only for the compounds curated in
    data/mappings/metabolite_compound_map.tsv; transporter links come from the
    curated data/mappings/transporter_substrates.tsv, each KO verified against
    KEGG BRITE ko02000. Writes
    data/mappings/metabolite_gene_links_<slug>.tsv plus a .provenance.json
    sidecar. The output is git-ignored and must not be committed (KEGG terms).
    See docs/metabolite_gene_links.md.
    """
    from mappings.build_metabolite_links import build
    from mappings.metabolite_links import clear_caches

    try:
        path = build(taxid=taxid, offline=offline)
    except (OSError, ValueError) as exc:
        click.echo(click.style(str(exc), fg="red"))
        sys.exit(1)
    clear_caches()
    prov = json.loads(path.with_suffix(".provenance.json").read_text())
    cov = prov["coverage"]
    by_type = cov["rows_by_link_type"]
    click.echo(click.style(f"Wrote {path} ({cov['rows']} links: {by_type['enzyme']} enzyme, "
                           f"{by_type['transporter']} transporter)", fg="green"))
    transporters = prov["transporter_substrates"]
    click.echo(f"  curated transporter KOs: {len(transporters['kos_used'])} in KEGG BRITE ko02000, "
               f"{len(transporters['rejected_not_in_ko02000'])} rejected (not in ko02000), "
               f"{len(transporters['kos_without_crg_genes'])} with no crg gene")
    click.echo(f"  compounds with links: {cov['compounds_with_links']} of {cov['compounds_queried']} queried"
               f" (currency skipped: {', '.join(prov['currency_metabolites']['skipped']) or 'none'})")
    click.echo(f"  hub compounds (not credited): {', '.join(cov['hub_compounds']) or 'none'}")
    click.echo(f"  KEGG genes: {cov['kegg_genes_current']} current, {cov['kegg_genes_retired_remapped']} "
               f"remapped from retired IDs, {cov['kegg_genes_unresolved']} unresolved")
    click.echo("  Not for redistribution: do not commit this file (docs/metabolite_gene_links.md).")


@main.group("autopilot")
def autopilot_group():
    """Watch study runs on Klone, report their state and (mode: resume) resume them.

    See docs/klone_autopilot_plan.md and docs/running_on_klone.md#autopilot.
    """


_autopilot_config = click.option("--config", "config_path", default=None, type=click.Path(),
                                 help="Settings file (default: config/autopilot.yaml).")


def _autopilot_github(cfg, required):
    from autopilot.github import GitHub, read_token

    token = read_token(cfg["token_file"])
    if token is None:
        if required:
            click.echo(click.style(f"No GitHub token: set GH_TOKEN or write one to {cfg['token_file']}.",
                                   fg="red"))
            sys.exit(1)
        return None
    return GitHub(cfg["github_repo"], token)


@autopilot_group.command("tick")
@_autopilot_config
@click.option("--local-only", is_flag=True,
              help="Write the ledger and status.md only; do not touch GitHub.")
def autopilot_tick_cmd(config_path, local_only):
    """One pass: read squeue/sacct, traces and logs; update the ledger, the status issue and alerts."""
    from autopilot.config import load_config
    from autopilot.github import open_alert
    from autopilot.tick import tick

    cfg = load_config(config_path)
    gh = None if local_only else _autopilot_github(cfg, required=True)
    try:
        res = tick(cfg, gh=gh)
    except Exception as exc:
        click.echo(click.style(f"tick failed: {exc}", fg="red"))
        if gh is not None:
            try:
                open_alert(gh, cfg, "tick error", f"`aree autopilot tick` failed:\n\n```\n{exc}\n```\n")
            except Exception as alert_exc:
                click.echo(click.style(f"could not open an alert either: {alert_exc}", fg="red"))
        sys.exit(1)
    click.echo(res["body"])
    if res["status_issue"]:
        click.echo(f"Status issue: #{res['status_issue']}; new alerts: {len(res['opened'])}")


@autopilot_group.command("status")
@_autopilot_config
def autopilot_status_cmd(config_path):
    """Print the status written by the last tick."""
    from autopilot.config import load_config
    from autopilot.tick import state_path

    path = state_path(load_config(config_path)).parent / "status.md"
    if not path.exists():
        click.echo("No tick has run yet (aree autopilot tick --local-only).")
        sys.exit(1)
    click.echo(path.read_text())


@autopilot_group.command("track")
@_autopilot_config
@click.option("--study", "study_id", required=True)
@click.option("--launch-dir", required=True, type=click.Path(),
              help="Directory nextflow was launched from (holds .nextflow.log).")
@click.option("--outdir", default=None, help="The run's --outdir (default: results_template).")
@click.option("--job-id", default=None, help="Current or last head job id.")
def autopilot_track_cmd(config_path, study_id, launch_dir, outdir, job_id):
    """Track a run whose head job is not named aree-<STUDY_ID>, or that already ended."""
    from autopilot.config import load_config
    from autopilot.tick import track

    rec = track(load_config(config_path), study_id, launch_dir, outdir, job_id)
    click.echo(f"Tracking {study_id}: launch dir {rec['launch_dir']}, results {rec['outdir']}")


@autopilot_group.command("launch")
@_autopilot_config
@click.option("--study", "study_id", required=True)
@click.option("--workflow", required=True, help="Workflow directory, e.g. workflows/methylation.")
@click.option("--study-config", required=True, help="The study's config, e.g. config/<STUDY_ID>.config.")
@click.option("-c", "run_configs", multiple=True,
              help="Run-only config(s), passed with -c in order (e.g. run_resources_klone.config).")
@click.option("--launch-dir", default=".", show_default=True, type=click.Path(file_okay=False),
              help="Directory the head job runs in (its .nextflow.log and Nextflow cache).")
@click.option("--outdir", default=None, help="The run's --outdir (default: results_template).")
def autopilot_launch_cmd(config_path, study_id, workflow, study_config, run_configs, launch_dir, outdir):
    """Submit a study's Nextflow head job (scripts/klone/head.sbatch) so the autopilot can resume it.

    The head job runs `nextflow run <workflow> -profile apptainer,klone -resume`.
    The submission is recorded in the ledger; with `mode: resume`, a later tick
    resubmits the same command if the head job is preempted or times out.
    """
    from autopilot.config import load_config
    from autopilot.tick import launch

    launch_dir = str(Path(launch_dir).resolve())
    def resolve(p):
        return str(Path(p).resolve())
    try:
        rec = launch(load_config(config_path), study_id, resolve(workflow), resolve(study_config),
                     launch_dir, outdir, [resolve(c) for c in run_configs])
    except (RuntimeError, subprocess.CalledProcessError, FileNotFoundError) as exc:
        click.echo(click.style(f"launch failed: {exc}", fg="red"))
        sys.exit(1)
    click.echo(click.style(f"Submitted {study_id} as job {rec['job_id']}", fg="green"))
    click.echo(f"  launch dir : {rec['launch_dir']}")
    click.echo(f"  results    : {rec['outdir']}")


@autopilot_group.command("pause")
@_autopilot_config
def autopilot_pause_cmd(config_path):
    """Stop the autopilot acting (it keeps reporting): creates state_dir/PAUSE."""
    from autopilot.config import load_config

    path = Path(load_config(config_path)["state_dir"]) / "PAUSE"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()
    click.echo(f"Paused ({path}). `aree autopilot unpause` resumes actions.")


@autopilot_group.command("unpause")
@_autopilot_config
def autopilot_unpause_cmd(config_path):
    """Let the autopilot act again (removes state_dir/PAUSE)."""
    from autopilot.config import load_config

    path = Path(load_config(config_path)["state_dir"]) / "PAUSE"
    path.unlink(missing_ok=True)
    click.echo("Unpaused. Actions also need `mode: resume` in config/autopilot.yaml.")


@autopilot_group.command("untrack")
@_autopilot_config
@click.argument("study_id")
def autopilot_untrack_cmd(config_path, study_id):
    """Stop tracking a run (after its outputs are copied off scrubbed, or it was abandoned)."""
    from autopilot.config import load_config
    from autopilot.tick import untrack

    if not untrack(load_config(config_path), study_id):
        click.echo(click.style(f"{study_id} was not tracked.", fg="yellow"))
        sys.exit(1)
    click.echo(f"Untracked {study_id}.")


@autopilot_group.command("check-heartbeat")
@_autopilot_config
@click.option("--max-age-hours", default=2.0, show_default=True, type=float)
def autopilot_check_heartbeat_cmd(config_path, max_age_hours):
    """Dead-man switch (run by GitHub Actions): alert if the autopilot stopped reporting."""
    from autopilot.config import load_config
    from autopilot.github import check_heartbeat

    cfg = load_config(config_path)
    outcome, message = check_heartbeat(_autopilot_github(cfg, required=True), cfg, max_age_hours)
    click.echo(f"{outcome}: {message}")
    if outcome == "stale":
        sys.exit(1)


if __name__ == "__main__":
    main()
