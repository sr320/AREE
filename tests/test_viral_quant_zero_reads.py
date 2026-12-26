"""VIRAL_QUANT records an uninfected library instead of failing the run.

Salmon exits 1 when fewer fragments map than --minAssignedFrags (10). For a
pathogen-challenge study that includes genuinely unexposed animals this is
the correct answer, not an error: on 2026-12-24 the first of nine clean 0 hpc
libraries in DECICOMP2025_POMS_AGE_RNASEQ aborted the whole run after FASTQC,
trimming and the Salmon index had finished for all 180 libraries.

Salmon still writes aux_info/meta_info.json and quant.sf in that case and
names the reason in quant_errors, so the module reads the counts back. These
tests run VIRAL_QUANT's real script body against a stand-in `salmon` that
reproduces, byte for byte, what the failed task left behind, and check that a
different failure still stops the run.
"""
from __future__ import annotations

import re
import subprocess
import textwrap

import pytest

from common import REPO_ROOT

MODULE = REPO_ROOT / "modules" / "rnaseq" / "viral_load.nf"

# What salmon 1.10.3 left in the work directory of the task that failed on
# raven (work/79/d4006ed8f25e3ed780749f904382d5): 24,301,756 fragments read,
# one mapped, quantification abandoned so quant.sf is zero.
FAILED_META = """\
{
    "salmon_version": "1.10.3",
    "quant_errors": [
        "insufficient_assigned_fragments"
    ],
    "num_processed": 24301756,
    "num_mapped": 1,
    "percent_mapped": 0.000004114928978794784
}
"""
FAILED_QUANT_SF = "Name\tLength\tEffectiveLength\tTPM\tNumReads\nNC_005881.2\t207439\t207439.000\t0.000000\t0.000\n"

MAPPED_META = """\
{
    "salmon_version": "1.10.3",
    "quant_errors": [],
    "num_processed": 20000000,
    "num_mapped": 4096
}
"""
MAPPED_QUANT_SF = "Name\tLength\tEffectiveLength\tTPM\tNumReads\nNC_005881.2\t207439\t207439.000\t12.500000\t4096.000\n"


def viral_quant_script(sample_id="ERR16003233"):
    """VIRAL_QUANT's script block as bash actually receives it."""
    text = MODULE.read_text()
    start = text.index("process VIRAL_QUANT {")
    body = text[start:text.index("\n    stub:", start)]
    script = body[body.index('"""', body.index("script:")) + 3:]
    script = script[:script.index('"""')]
    script = textwrap.dedent(script)
    # Groovy unescaping: \\ is one backslash, \$ is a literal dollar.
    script = script.replace("\\\\", "\\").replace("\\$", "$")
    for name, value in {
        "viral_index": "viral_index",
        "input": "-1 r1.fastq.gz -2 r2.fastq.gz",
        "task.cpus": "2",
        "sample_id": sample_id,
        "task.process": "VIRAL_QUANT",
    }.items():
        script = script.replace("${" + name + "}", value)
    assert "${" not in script, f"unsubstituted Nextflow variable in:\n{script}"
    return script


def run_viral_quant(tmp_path, *, exit_code, meta, quant_sf):
    """Run the real script body with a stand-in salmon, return (proc, tsv text)."""
    fake = tmp_path / "bin"
    fake.mkdir()
    lines = [
        "#!/usr/bin/env bash",
        'if [ "$1" = --version ]; then echo "salmon 1.10.3"; exit 0; fi',
        "mkdir -p viral_quant/aux_info",
    ]
    for content, dest in ((meta, "viral_quant/aux_info/meta_info.json"), (quant_sf, "viral_quant/quant.sf")):
        if content is not None:
            lines += ["cat > " + dest + " <<'EOF_FILE'", content.rstrip("\n"), "EOF_FILE"]
    lines.append("exit " + str(exit_code))
    salmon = fake / "salmon"
    salmon.write_text("\n".join(lines) + "\n")
    salmon.chmod(0o755)
    proc = subprocess.run(
        ["bash", "-ue", "-c", viral_quant_script()],
        cwd=tmp_path, capture_output=True, text=True,
        env={"PATH": str(fake) + ":/usr/bin:/bin", "HOME": str(tmp_path)},
    )
    tsv = tmp_path / "ERR16003233.viral.tsv"
    return proc, tsv.read_text() if tsv.exists() else None


def test_too_few_fragments_is_recorded_not_fatal(tmp_path):
    """The 2026-12-24 failure: salmon exits 1, the module reports the counts."""
    proc, tsv = run_viral_quant(tmp_path, exit_code=1, meta=FAILED_META, quant_sf=FAILED_QUANT_SF)
    assert proc.returncode == 0, f"VIRAL_QUANT still failed:\n{proc.stderr}"
    rows = [line.split("\t") for line in tsv.strip().split("\n")]
    assert rows[0] == ["library_id", "pairs_processed", "viral_pairs", "quant_status"]
    assert rows[1] == ["ERR16003233", "24301756", "1", "insufficient_assigned_fragments"]


def test_the_count_is_num_mapped_not_the_abandoned_quant_sf(tmp_path):
    """quant.sf reads 0.000 for this task; reporting that would hide a detection.

    A library with 1-9 viral fragments is below salmon's minimum but is not
    clean, and in a disease study the difference decides whether a control is
    uninfected. The raw mapped count is what gets recorded.
    """
    _, tsv = run_viral_quant(tmp_path, exit_code=1, meta=FAILED_META, quant_sf=FAILED_QUANT_SF)
    viral_pairs = tsv.strip().split("\n")[1].split("\t")[2]
    assert viral_pairs == "1"
    assert viral_pairs != "0", "the abandoned quant.sf would have reported this animal as clean"


def test_a_normal_run_still_sums_quant_sf(tmp_path):
    proc, tsv = run_viral_quant(tmp_path, exit_code=0, meta=MAPPED_META, quant_sf=MAPPED_QUANT_SF)
    assert proc.returncode == 0, proc.stderr
    assert tsv.strip().split("\n")[1].split("\t") == ["ERR16003233", "20000000", "4096", "ok"]


@pytest.mark.parametrize("meta", [None, '{"salmon_version": "1.10.3", "quant_errors": ["index_mismatch"]}'])
def test_any_other_salmon_failure_still_stops_the_run(tmp_path, meta):
    """Only insufficient_assigned_fragments is tolerated."""
    proc, tsv = run_viral_quant(tmp_path, exit_code=1, meta=meta, quant_sf=None)
    assert proc.returncode != 0, "a real salmon failure was swallowed"
    assert tsv is None, "a result table was written for a failed quantification"


def test_summary_warns_when_a_library_was_not_quantified():
    """VIRAL_SUMMARY surfaces the partial count rather than passing it off."""
    text = MODULE.read_text()
    assert "viral_quant_not_quantified" in text
    assert 'rec.get("quant_status")' in text


def test_summary_reads_tables_written_before_the_column_existed():
    """Committed viral_load inputs from earlier runs have no quant_status."""
    text = MODULE.read_text()
    assert 'rec.get("quant_status") or "ok"' in text


def test_module_script_has_no_unsubstituted_variables():
    viral_quant_script()
