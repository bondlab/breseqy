import gzip

from breseqy.engine.inputs import inspect_reads, inspect_reference, mate_key, preflight

GBK = """LOCUS       chr1    12 bp    DNA     linear   BCT 01-JAN-2020
FEATURES             Location/Qualifiers
     CDS             1..9
                     /locus_tag="A_1"
ORIGIN
        1 atgaaatag ccc
//
"""
FQ = "@r1\nACGTACGTAC\n+\nIIIIIIIIII\n" * 200


def test_reference_formats(tmp_path):
    g = tmp_path / "ref.gbk"; g.write_text(GBK)
    f = tmp_path / "ref.fa"; f.write_text(">a\nACGT\nAC\n>b\nAA\n")
    gff = tmp_path / "ref.gff3"; gff.write_text("##gff-version 3\nchr\t.\tCDS\t1\t9\t.\t+\t0\tID=x\n")
    junk = tmp_path / "x.txt"; junk.write_text("hello")
    gi = inspect_reference(g)
    assert (gi.format, gi.records, gi.length, gi.cds) == ("genbank", 1, 12, 1)
    fi = inspect_reference(f)
    assert (fi.format, fi.records, fi.length) == ("fasta", 2, 8)
    assert inspect_reference(gff).length == 0
    assert inspect_reference(junk).format == "unknown"


def test_reads_formats(tmp_path):
    plain = tmp_path / "s_R1.fastq"; plain.write_text(FQ)
    gz = tmp_path / "s_R2.fastq.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(FQ)
    sam = tmp_path / "a.sam"; sam.write_text("@HD\tVN:1.6\n")
    assert inspect_reads(plain).format == "fastq"
    i = inspect_reads(gz)
    assert i.format == "fastq" and i.compressed and i.first_read_length == 10
    assert inspect_reads(sam).format == "sam"


def test_mate_keys():
    assert mate_key("EHH_25_S72_R1_001.fastq.gz") == ("EHH_25_S72_R#_001.fastq.gz", "1")
    assert mate_key("x_2.fq")[1] == "2"
    assert mate_key("reads.fastq") is None


def test_preflight_errors_and_warnings(tmp_path):
    g = tmp_path / "ref.gbk"; g.write_text(GBK)
    nocds = tmp_path / "plasmid.gbk"; nocds.write_text(GBK.replace("     CDS             1..9\n", ""))
    r1 = tmp_path / "s_R1.fastq"; r1.write_text(FQ)
    gff = tmp_path / "ref.gff3"; gff.write_text("##gff-version 3\n")
    pf = preflight([str(g), str(nocds)], [str(r1)], str(tmp_path / "out"))
    assert pf.errors() == []
    w = " ".join(pf.warnings())
    assert "plasmid.gbk" in w and "no genes" in w
    assert "R2" not in w           # breseq ignores pairing: a lone R1 is only a log note
    assert any("R2 file" in i.message for i in pf.issues if i.level == "info")
    pf2 = preflight([str(gff)], [str(g)], str(tmp_path / "out"))
    e = " ".join(pf2.errors())
    assert "##FASTA" in e and "FASTQ" in e
