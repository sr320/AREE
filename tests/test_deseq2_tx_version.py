"""The DESeq2 step strips transcript versions only when that is safe.

tximport's ignoreTxVersion cuts transcript ids at the first dot. For RefSeq ids
(XM_011421234.3) that drops the version; for GenBank-route ids
(lcl|CACVKT020000001.1_mrna_1) it leaves the scaffold name, so every gene on
a scaffold merged into one (seen in the first M. coruscus run: 4,507 genes
tested out of 58,540). The R function between the BEGIN/END markers in the
module is run here as written, then through tximport on toy Salmon output.
"""
from __future__ import annotations

import shutil
import subprocess

import pytest

from common import REPO_ROOT

MODULE = REPO_ROOT / "modules/rnaseq/differential_expression_deseq2.nf"


def _policy_source() -> str:
    text = MODULE.read_text()
    body = text.split("# BEGIN tx_version_policy", 1)[1].split("# END tx_version_policy", 1)[0]
    # The module is a Nextflow script string: \$ is $ and \\\\ is \\ in R.
    return body.replace("\\$", "$").replace("\\\\\\\\", "\\\\")


def test_module_uses_the_policy_for_both_tximport_calls():
    text = MODULE.read_text()
    assert text.count("ignoreTxVersion = strip_tx_version") == 2
    assert "tx2gene = tx2gene, ignoreTxVersion = TRUE" not in text
    assert '"transcript_version_stripped"' in text


def _rscript(code: str, tmp_path) -> subprocess.CompletedProcess:
    script = tmp_path / "run.R"
    script.write_text(_policy_source() + "\n" + code)
    return subprocess.run(["Rscript", str(script)], capture_output=True, text=True)


needs_r = pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not available")


def _tximport_available() -> bool:
    if shutil.which("Rscript") is None:
        return False
    r = subprocess.run(["Rscript", "-e", "suppressMessages(library(tximport))"], capture_output=True)
    return r.returncode == 0


QUANT_HEADER = "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"


def _write_quant(path, names_reads):
    path.parent.mkdir(parents=True)
    rows = "".join(f"{n}\t1000\t800\t1.0\t{r}\n" for n, r in names_reads)
    path.write_text(QUANT_HEADER + rows)


TX_CHECK = """
tx2gene <- data.frame(transcript_id = ids, gene_id = genes, stringsAsFactors = FALSE)
p <- tx_version_policy(tx2gene)
cat(p$strip, nrow(p$tx2gene), paste(p$tx2gene$transcript_id, collapse = ","), "\\n")
"""


@needs_r
def test_refseq_ids_are_stripped(tmp_path):
    code = 'ids <- c("XM_1.1", "XM_2.3", "XR_3.1"); genes <- c("100", "100", "200")\n' + TX_CHECK
    r = _rscript(code, tmp_path)
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == ["TRUE", "3", "XM_1,XM_2,XR_3"]


@needs_r
def test_genbank_ids_are_kept_whole(tmp_path):
    code = ('ids <- c("lcl|CACV01.1_mrna_1", "lcl|CACV01.1_mrna_2", "lcl|CACV02.1_mrna_3"); '
            'genes <- c("MCOR_1", "MCOR_2", "MCOR_3")\n' + TX_CHECK)
    r = _rscript(code, tmp_path)
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == ["FALSE", "3", "lcl|CACV01.1_mrna_1,lcl|CACV01.1_mrna_2,lcl|CACV02.1_mrna_3"]
    assert "kept whole" in r.stderr


@needs_r
def test_a_transcript_mapped_to_two_genes_is_refused(tmp_path):
    code = 'ids <- c("XM_1.1", "XM_1.1"); genes <- c("100", "200")\n' + TX_CHECK
    r = _rscript(code, tmp_path)
    assert r.returncode != 0
    assert "more than one gene_id" in r.stderr


@pytest.mark.skipif(not _tximport_available(), reason="tximport not installed")
def test_genbank_genes_survive_tximport(tmp_path):
    names = ["lcl|CACV01.1_mrna_1", "lcl|CACV01.1_mrna_2", "lcl|CACV02.1_mrna_3"]
    for s in ("s1", "s2"):
        _write_quant(tmp_path / s / "quant.sf", zip(names, (10, 20, 30)))
    code = f"""
suppressMessages(library(tximport))
tx2gene <- data.frame(transcript_id = c({", ".join(repr(n).replace("'", '"') for n in names)}),
                      gene_id = c("MCOR_1", "MCOR_2", "MCOR_3"), stringsAsFactors = FALSE)
p <- tx_version_policy(tx2gene)
files <- c(s1 = "{tmp_path}/s1/quant.sf", s2 = "{tmp_path}/s2/quant.sf")
txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = p$tx2gene,
                                 ignoreTxVersion = p$strip))
cat(sort(rownames(txi$counts)), "\\n")
"""
    r = _rscript(code, tmp_path)
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == ["MCOR_1", "MCOR_2", "MCOR_3"]
