"""Tests for `aree fetch-reference` (src/intake/reference_bundle.py).

Network-free: NCBI's directory listing, md5checksums.txt and the compressed
files are served from a fake built in tmp_path.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import shutil

import pytest

import intake.reference_bundle as rb

ACC = "GCF_000000001.1"
FOLDER = f"{ACC}_TestAsm1.0"
RELEASE = f"{ACC}-RS_2025_01"

GTF = f"""#gtf-version 2.2
#!genome-build TestAsm1.0
#!genome-build-accession NCBI_Assembly:{ACC}
#!annotation-source NCBI RefSeq {RELEASE}
chr1\tGnomon\tgene\t1\t900\t.\t+\t.\tgene_id "LOC100"; transcript_id ""; db_xref "GeneID:100";
chr1\tGnomon\ttranscript\t1\t900\t.\t+\t.\tgene_id "LOC100"; transcript_id "XM_2.1"; db_xref "GeneID:100";
chr1\tGnomon\texon\t1\t900\t.\t+\t.\tgene_id "LOC100"; transcript_id "XM_2.1"; db_xref "GeneID:100";
chr1\tGnomon\ttranscript\t1\t800\t.\t+\t.\tgene_id "LOC100"; transcript_id "XM_1.1"; db_xref "GeneID:100";
chr1\tGnomon\ttranscript\t1\t800\t.\t+\t.\tgene_id "LOC100"; transcript_id "XM_1.1"; db_xref "GeneID:100";
chr2\tGnomon\ttranscript\t1\t500\t.\t-\t.\tgene_id "LOC200"; transcript_id "XM_3.1"; db_xref "GeneID:200";
chr2\tRefSeq\ttranscript\t1\t500\t.\t-\t.\tgene_id "orphan"; transcript_id "XR_9.1";
"""
RNA = ">XM_1.1\nACGT\n>XM_2.1\nACGTACGT\n>XM_3.1\nTTTT\n"

# Gene 100 has two isoforms (XP_1.1 is longer); gene 200 has two of equal
# length (the lower accession wins). The gene CDS row for gene 300 has no protein.
FEATURE_TABLE = (
    "# feature\tclass\tproduct_accession\tGeneID\tproduct_length\n"
    "gene\tprotein_coding\t\t100\t\n"
    "CDS\twith_protein\tXP_2.1\t100\t3\n"
    "CDS\twith_protein\tXP_1.1\t100\t5\n"
    "CDS\twith_protein\tXP_9.1\t200\t4\n"
    "CDS\twith_protein\tXP_8.1\t200\t4\n"
    "CDS\twithout_protein\t\t300\t\n"
)
PROTEINS = ">XP_1.1 iso1\nMKLVA\n>XP_2.1 iso2\nMKL\n>XP_8.1 b\nMQQQ\n>XP_9.1 a\nMRRR\n"


def _md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()  # noqa: S324


@pytest.fixture
def fake_ncbi(tmp_path, monkeypatch):
    """A fake NCBI folder plus a registered RefSeq assembly with a crosswalk."""
    remote = tmp_path / "ncbi"
    remote.mkdir()
    for suffix, text in (("_rna.fna.gz", RNA), ("_genomic.gtf.gz", GTF),
                         ("_genomic.fna.gz", ">chr1\nACGT\n>chr2\nACGT\n"),
                         ("_protein.faa.gz", PROTEINS), ("_feature_table.txt.gz", FEATURE_TABLE)):
        with gzip.open(remote / f"{FOLDER}{suffix}", "wt") as fh:
            fh.write(text)
    md5_text = "".join(f"{_md5(p)}  ./{p.name}\n" for p in sorted(remote.iterdir()))

    crosswalk = tmp_path / "test_gene_id_crosswalk.tsv"
    crosswalk.write_text("# test\nncbi_gene_id\tgene_symbol\n100\tLOC100\n")

    record = {
        "assembly_id": "TestAsm1.0", "species": "Testus testus", "ncbi_taxid": 1,
        "ncbi_assembly_accession": ACC, "annotation_release": RELEASE,
        "identifier_crosswalk": str(crosswalk),
    }
    monkeypatch.setattr(rb, "resolve_assembly", lambda value: record if value in (ACC, "TestAsm1.0") else None)

    listing = f'<a href="{FOLDER}/">{FOLDER}/</a> <a href="../">../</a>'
    calls = {"downloads": 0}

    def get_text(url):
        if url.endswith("md5checksums.txt"):
            return md5_text
        assert url == rb.accession_dir_url(ACC), url
        return listing

    def download(url, dest):
        calls["downloads"] += 1
        shutil.copy(remote / url.rsplit("/", 1)[1], dest)

    return {"record": record, "remote": remote, "get_text": get_text, "download": download,
            "calls": calls, "dest": tmp_path / "bundle"}


def _fetch(fake, **kwargs):
    return rb.fetch_bundle(ACC, dest=fake["dest"], get_text=fake["get_text"],
                           download=fake["download"], today="2026-10-12", **kwargs)


# --------------------------------------------------------------------------- #
# Pure helpers
# --------------------------------------------------------------------------- #


def test_accession_dir_url():
    assert rb.accession_dir_url("GCF_965363235.1") == (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/965/363/235/")
    with pytest.raises(rb.ReferenceBundleError):
        rb.accession_dir_url("xbMytGall1.hap1.1")


def test_folder_is_read_from_the_listing_not_reconstructed():
    html = '<a href="GCF_965363235.1_xbMytGall1.hap1.1/">x</a><a href="GCF_965363235.2_other/">y</a>'
    assert rb.find_assembly_folder(html, "GCF_965363235.1") == "GCF_965363235.1_xbMytGall1.hap1.1"
    with pytest.raises(rb.ReferenceBundleError, match="expected one folder"):
        rb.find_assembly_folder("<html></html>", "GCF_965363235.1")


def test_parse_md5_listing_strips_dot_slash():
    assert rb.parse_md5_listing("abc  ./x_rna.fna.gz\nbad line here\n") == {"x_rna.fna.gz": "abc"}


def test_tx2gene_is_sorted_unique_and_skips_transcripts_without_a_gene(tmp_path):
    gtf = tmp_path / "genomic.gtf"
    gtf.write_text(GTF)
    # XR_9.1 has no GeneID: the original awk would have given it gene 200
    # (its variables were never reset); it must be skipped instead.
    assert rb.build_tx2gene(gtf) == [("XM_1.1", "100"), ("XM_2.1", "100"), ("XM_3.1", "200")]


@pytest.mark.parametrize(
    "registered,source,expected",
    [
        (RELEASE, f"NCBI RefSeq {RELEASE}", True),
        ("NCBI Mytilus californianus Annotation Release 100",
         "NCBI Mytilus californianus Annotation Release 100", True),
        # The GTF header inserts "RefSeq" into the older release name.
        ("NCBI Mytilus californianus Annotation Release 100",
         "NCBI RefSeq Mytilus californianus Annotation Release 100", True),
        ("NCBI Mytilus californianus Annotation Release 100",
         "NCBI RefSeq Mytilus californianus Annotation Release 101", False),
        (RELEASE, f"NCBI RefSeq {ACC}-RS_2026_03", False),
        (RELEASE, None, False),
    ],
)
def test_annotation_release_matching(registered, source, expected):
    assert rb.annotation_release_matches(registered, source) is expected


# --------------------------------------------------------------------------- #
# Fetch, verify, record
# --------------------------------------------------------------------------- #


def test_fetch_writes_the_bundle_and_its_provenance(fake_ncbi):
    prov = _fetch(fake_ncbi)
    dest = fake_ncbi["dest"]

    assert (dest / "rna.fna").read_text() == RNA
    assert (dest / "tx2gene.tsv").read_text() == "XM_1.1\t100\nXM_2.1\t100\nXM_3.1\t200\n"
    assert not (dest / "genomic.fna").exists()

    on_disk = json.loads((dest / rb.PROVENANCE_NAME).read_text())
    assert on_disk == prov
    assert prov["annotation_release_matches_registry"] is True
    assert prov["tx2gene"] == {"transcripts": 3, "genes": 2}
    assert {f["file"] for f in prov["files"]} == {"rna.fna", "genomic.gtf", "tx2gene.tsv"}
    assert all(f["source_md5_ncbi"] for f in prov["files"] if "source_file" in f)
    # GeneID 200 is not in the crosswalk: half the bundle's genes would be unresolved.
    cov = prov["crosswalk_coverage"]
    assert (cov["found_in_crosswalk"], cov["pct"], cov["missing_examples"]) == (1, 50.0, ["200"])
    assert rb.check_bundle(dest) == []


def test_genome_is_fetched_only_when_asked(fake_ncbi):
    prov = _fetch(fake_ncbi, with_genome=True)
    assert (fake_ncbi["dest"] / "genomic.fna").exists()
    assert "genomic.fna" in {f["file"] for f in prov["files"]}


def test_verified_files_are_reused_not_downloaded_again(fake_ncbi):
    _fetch(fake_ncbi)
    first = fake_ncbi["calls"]["downloads"]
    _fetch(fake_ncbi, with_genome=True)
    assert fake_ncbi["calls"]["downloads"] == first + 1  # only the genome


def test_md5_mismatch_is_refused_and_the_file_deleted(fake_ncbi):
    def corrupt(url, dest):
        dest.write_bytes(b"not what NCBI published")

    with pytest.raises(rb.ReferenceBundleError, match="does not match NCBI"):
        rb.fetch_bundle(ACC, dest=fake_ncbi["dest"], get_text=fake_ncbi["get_text"],
                        download=corrupt)
    assert not list(fake_ncbi["dest"].glob("*.gz"))


def test_check_detects_a_modified_file(fake_ncbi):
    _fetch(fake_ncbi)
    (fake_ncbi["dest"] / "tx2gene.tsv").write_text("XM_1.1\t999\n")
    assert any("tx2gene.tsv" in p for p in rb.check_bundle(fake_ncbi["dest"]))


def test_check_without_provenance_fails(tmp_path):
    assert any("missing" in p for p in rb.check_bundle(tmp_path))


def test_a_reannotated_assembly_is_recorded_and_flagged(fake_ncbi):
    """NCBI can replace an assembly's annotation in place. The bundle must say so
    rather than let evidence claim the registered release."""
    fake_ncbi["record"]["annotation_release"] = f"{ACC}-RS_2023_01"
    prov = _fetch(fake_ncbi)
    assert prov["annotation_release_matches_registry"] is False
    assert any("does not name the registered release" in p for p in rb.check_bundle(fake_ncbi["dest"]))


def test_refuses_an_assembly_without_refseq_annotation():
    """The real registry: the Roslin oyster assembly has no RefSeq annotation."""
    with pytest.raises(rb.ReferenceBundleError, match="no NCBI RefSeq annotation"):
        rb.plan_bundle("cgigas_uk_roslin_v1", get_text=lambda url: "")
    with pytest.raises(rb.ReferenceBundleError, match="not in data/reference"):
        rb.plan_bundle("made_up_assembly", get_text=lambda url: "")


def test_every_species_reference_assembly_can_have_a_bundle():
    """Raw reanalysis needs a RefSeq transcriptome and GTF, which NCBI publishes only
    for RefSeq-annotated (GCF_) assemblies with an annotation release."""
    from common import load_assemblies

    for record in load_assemblies().values():
        if record.get("is_ncbi_reference"):
            assert record["ncbi_assembly_accession"].startswith("GCF_"), record["assembly_id"]
            assert record.get("annotation_release"), record["assembly_id"]
            rb.accession_dir_url(record["ncbi_assembly_accession"])


# --------------------------------------------------------------------------- #
# Primary proteome (input to orthogroup inference)
# --------------------------------------------------------------------------- #


def test_primary_proteome_keeps_the_longest_protein_per_gene(tmp_path):
    (tmp_path / "ft.txt").write_text(FEATURE_TABLE)
    (tmp_path / "p.faa").write_text(PROTEINS)
    out = rb.build_primary_proteome(tmp_path / "p.faa", tmp_path / "ft.txt")
    assert out == [("100", "XP_1.1", "MKLVA"), ("200", "XP_8.1", "MQQQ")]


def test_primary_proteome_fails_when_a_chosen_protein_is_missing(tmp_path):
    (tmp_path / "ft.txt").write_text(FEATURE_TABLE)
    (tmp_path / "p.faa").write_text(">XP_1.1\nMKLVA\n")
    with pytest.raises(rb.ReferenceBundleError, match="absent"):
        rb.build_primary_proteome(tmp_path / "p.faa", tmp_path / "ft.txt")


def test_fetch_with_proteins_writes_a_gene_keyed_proteome_and_records_it(fake_ncbi):
    prov = _fetch(fake_ncbi, with_proteins=True)
    text = (fake_ncbi["dest"] / "primary_proteins.faa").read_text()
    assert text == ">100 XP_1.1\nMKLVA\n>200 XP_8.1\nMQQQ\n"
    assert "primary_proteins.faa" in {f["file"] for f in prov["files"]}
    assert prov["primary_proteome"]["genes"] == 2
    assert "longest" in prov["primary_proteome"]["rule"]
    # Gene 200 is not in the fixture crosswalk.
    assert prov["primary_proteome"]["crosswalk_coverage"]["found_in_crosswalk"] == 1
    assert rb.check_bundle(fake_ncbi["dest"]) == []


def test_proteins_are_not_fetched_unless_asked(fake_ncbi):
    prov = _fetch(fake_ncbi)
    assert "primary_proteome" not in prov
    assert not (fake_ncbi["dest"] / "protein.faa").exists()


# --------------------------------------------------------------------------- #
# GenBank route: a GCA_ assembly carrying its authors' annotation
# --------------------------------------------------------------------------- #

GB_ACC = "GCA_000000002.1"
GB_FOLDER = f"{GB_ACC}_GbAsm1"
GB_GTF = f"""#gtf-version 2.2
#!genome-build GbAsm1
#!genome-build-accession NCBI_Assembly:{GB_ACC}
ctg1\tEMBL\tgene\t1\t900\t.\t+\t.\tgene_id "TST_1"; transcript_id ""; locus_tag "TST_1";
ctg1\tEMBL\ttranscript\t1\t900\t.\t+\t.\tgene_id "TST_1"; transcript_id "unassigned_transcript_1"; locus_tag "TST_1";
ctg1\tEMBL\ttranscript\t1\t800\t.\t+\t.\tgene_id "TST_1"; transcript_id "unassigned_transcript_2"; locus_tag "TST_1";
ctg2\tEMBL\ttranscript\t1\t500\t.\t-\t.\tgene_id "TST_2"; transcript_id "unassigned_transcript_3"; locus_tag "TST_2";
"""
GB_RNA = (">lcl|ctg1_mrna_1 [locus_tag=TST_1] [location=1..900] [gbkey=mRNA]\nACGT\n"
          ">lcl|ctg1_mrna_2 [locus_tag=TST_1] [location=1..800] [gbkey=mRNA]\nACG\n"
          ">lcl|ctg2_mrna_3 [locus_tag=TST_2] [location=complement(1..500)] [gbkey=mRNA]\nTTT\n")


@pytest.fixture
def fake_genbank(tmp_path, monkeypatch):
    """A fake NCBI GenBank folder plus a registered GCA_ assembly with a GFF-route crosswalk."""
    remote = tmp_path / "ncbi_gb"
    remote.mkdir()
    for suffix, text in (("_rna_from_genomic.fna.gz", GB_RNA), ("_genomic.gtf.gz", GB_GTF),
                         ("_genomic.fna.gz", ">ctg1\nACGT\n>ctg2\nACGT\n")):
        with gzip.open(remote / f"{GB_FOLDER}{suffix}", "wt") as fh:
            fh.write(text)
    md5_text = "".join(f"{_md5(p)}  ./{p.name}\n" for p in sorted(remote.iterdir()))
    crosswalk = tmp_path / "gb_gene_id_crosswalk.tsv"
    crosswalk.write_text("# test\ngene_id\tncbi_gene_id\tgene_symbol\nTST_1\t\tABC1\n")
    record = {
        "assembly_id": "GbAsm1", "species": "Testus genbankus", "ncbi_taxid": 2,
        "ncbi_assembly_accession": GB_ACC, "is_ncbi_reference": False,
        "annotation_release": "GenBank annotation submitted by Test University",
        "identifier_crosswalk": str(crosswalk),
    }
    monkeypatch.setattr(rb, "resolve_assembly", lambda value: record if value in (GB_ACC, "GbAsm1") else None)
    listing = f'<a href="{GB_FOLDER}/">{GB_FOLDER}/</a>'

    def get_text(url):
        if url.endswith("md5checksums.txt"):
            return md5_text
        assert url == rb.accession_dir_url(GB_ACC), url
        return listing

    def download(url, dest):
        shutil.copy(remote / url.rsplit("/", 1)[1], dest)

    return {"record": record, "remote": remote, "get_text": get_text, "download": download,
            "dest": tmp_path / "gb_bundle"}


def _fetch_gb(fake, **kwargs):
    return rb.fetch_bundle(GB_ACC, dest=fake["dest"], get_text=fake["get_text"],
                           download=fake["download"], today="2026-12-06", **kwargs)


def test_genbank_plan_uses_rna_from_genomic(fake_genbank):
    plan = rb.plan_bundle(GB_ACC, get_text=fake_genbank["get_text"])
    assert plan["route"] == "genbank"
    assert {f["remote"]: f["local"] for f in plan["files"]} == {
        f"{GB_FOLDER}_rna_from_genomic.fna.gz": "rna.fna",
        f"{GB_FOLDER}_genomic.gtf.gz": "genomic.gtf",
    }


def test_genbank_tx2gene_maps_salmon_names_to_locus_tags(fake_genbank):
    prov = _fetch_gb(fake_genbank)
    tx2gene = (fake_genbank["dest"] / "tx2gene.tsv").read_text().splitlines()
    assert tx2gene == ["lcl|ctg1_mrna_1\tTST_1", "lcl|ctg1_mrna_2\tTST_1", "lcl|ctg2_mrna_3\tTST_2"]
    assert prov["route"] == "genbank"
    assert prov["tx2gene"] == {"transcripts": 3, "genes": 2}
    assert prov["annotation_release_matches_registry"] is True
    entry = next(f for f in prov["files"] if f["file"] == "tx2gene.tsv")
    assert entry["derived_from"] == "rna.fna"
    cov = prov["crosswalk_coverage"]
    assert cov["key"] == "gene_id" and cov["found_in_crosswalk"] == 1 and cov["missing_examples"] == ["TST_2"]
    assert rb.check_bundle(fake_genbank["dest"]) == []


def test_genbank_refuses_a_transcript_without_a_locus_tag(tmp_path):
    fasta = tmp_path / "rna.fna"
    fasta.write_text(">lcl|a_mrna_1 [locus_tag=X_1]\nA\n>lcl|a_mrna_2 [gbkey=mRNA]\nC\n")
    with pytest.raises(rb.ReferenceBundleError, match="no locus_tag"):
        rb.build_tx2gene_from_fasta(fasta)


def test_genbank_refuses_mismatched_transcript_counts(fake_genbank):
    with gzip.open(fake_genbank["remote"] / f"{GB_FOLDER}_genomic.gtf.gz", "wt") as fh:
        fh.write(GB_GTF.rsplit("\n", 2)[0] + "\n")  # drop the last transcript
    md5_text = "".join(f"{_md5(p)}  ./{p.name}\n" for p in sorted(fake_genbank["remote"].iterdir()))
    get_text = fake_genbank["get_text"]
    fake_genbank["get_text"] = lambda url: md5_text if url.endswith("md5checksums.txt") else get_text(url)
    with pytest.raises(rb.ReferenceBundleError, match="do not describe the same annotation"):
        _fetch_gb(fake_genbank)


def test_genbank_flags_a_gtf_from_another_assembly(fake_genbank):
    fake_genbank["record"]["ncbi_assembly_accession"] = "GCA_000000002.2"
    with pytest.raises(rb.ReferenceBundleError):
        # The folder lookup for the new version finds nothing in the old listing.
        _fetch_gb(fake_genbank)
    fake_genbank["record"]["ncbi_assembly_accession"] = GB_ACC
    _fetch_gb(fake_genbank)
    prov_path = fake_genbank["dest"] / rb.PROVENANCE_NAME
    prov = json.loads(prov_path.read_text())
    prov["annotation_release_matches_registry"] = False
    prov_path.write_text(json.dumps(prov))
    assert any("genome-build-accession" in p for p in rb.check_bundle(fake_genbank["dest"]))


def test_genbank_refuses_proteins(fake_genbank):
    with pytest.raises(rb.ReferenceBundleError, match="--proteins needs a RefSeq assembly"):
        rb.plan_bundle(GB_ACC, get_text=fake_genbank["get_text"], with_proteins=True)


def test_real_registry_routes():
    """MCOR1.1 (authors' GenBank annotation) can have a bundle; the unannotated
    cockle assembly and the RefSeq-less Roslin oyster assembly cannot."""
    from common import resolve_assembly

    assert rb.bundle_route(resolve_assembly("GCA_011752425.2")) == "genbank"
    assert rb.bundle_route(resolve_assembly("GCF_963853765.1")) == "refseq"
    with pytest.raises(rb.ReferenceBundleError, match="no registered annotation"):
        rb.bundle_route(resolve_assembly("xbCliNutt1.hap2.1"))
    with pytest.raises(rb.ReferenceBundleError, match="no NCBI RefSeq annotation"):
        rb.bundle_route(resolve_assembly("cgigas_uk_roslin_v1"))
