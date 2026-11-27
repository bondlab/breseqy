"""GenBank repair, full read-file check and post-run QC."""
import gzip
import json

from breseqy.engine.genbank_check import check_genbank
from breseqy.engine.inputs import check_read_file, verify_reads
from breseqy.report.qc import run_qc

SEQ = "atgaaacgcattagcaccaccattaccaccaccatcaccattaccacaggtaacggtgcgggctga" * 30   # 1980 bp


def _gbk(locus: str, features: str, seq: str = SEQ) -> str:
    origin = "".join(f"{i + 1:>9} " + " ".join(seq[i + j:i + j + 10] for j in range(0, 60, 10)).rstrip() + "\n"
                     for i in range(0, len(seq), 60))
    return f"{locus}\nFEATURES             Location/Qualifiers\n{features}ORIGIN\n{origin}//\n"


FEATS = ('     gene            10..300\n                     /locus_tag="IS1"\n'
         '     CDS             10..300\n                     /locus_tag="IS1"\n'
         '                     /translation="MKR"\n'
         '     gene            1000..1290\n                     /locus_tag="IS1"\n'
         '     CDS             complement(1000..\n                     1290)\n                     /locus_tag="IS1"\n'
         '     gene            1500..1600\n                     /locus_tag="ABC1"\n')
GOOD_LOCUS = "LOCUS       chr1                    1980 bp    DNA     circular BCT 01-JAN-2020"


def test_clean_genbank_has_no_problems(tmp_path):
    p = tmp_path / "ok.gbk"
    clean = ('     gene            10..300\n                     /locus_tag="IS1"\n'
             '     CDS             10..300\n                     /locus_tag="IS1"\n'
             '     gene            1000..1290\n                     /locus_tag="IS2"\n')
    p.write_text(_gbk(GOOD_LOCUS, clean))
    assert check_genbank(p).ok


def test_duplicate_tags_renamed_per_copy(tmp_path):
    p = tmp_path / "ref.gbk"
    p.write_text(_gbk(GOOD_LOCUS, FEATS))
    c = check_genbank(p)
    assert [x.kind for x in c.problems] == ["duplicate_tag"]
    out = c.write_fixed()
    assert out.name == "ref_breseqy.gbk"
    text = out.read_text()
    assert text.count('/locus_tag="IS1"') == 2 and text.count('/locus_tag="IS1_2"') == 2   # gene + CDS each
    assert check_genbank(out).ok
    assert p.read_text() == _gbk(GOOD_LOCUS, FEATS)          # original untouched


def test_crlf_bom_glued_locus_and_odd_bases_fixed(tmp_path):
    bad_seq = SEQ[:100] + "ry-" + SEQ[103:]
    text = _gbk("LOCUS       AE017180.31980 bp    DNA     circular BCT 01-JAN-2020", "", bad_seq)
    p = tmp_path / "bad.gb"
    p.write_bytes(b"\xef\xbb\xbf" + text.replace("\n", "\r\n").encode())
    c = check_genbank(p)
    assert {x.kind for x in c.problems} == {"bom", "line_endings", "locus", "bases"}
    out = c.write_fixed()
    raw = out.read_bytes()
    assert not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw
    assert raw.split(b"\n")[0].split()[1:4] == [b"AE017180.3", b"1980", b"bp"]
    assert check_genbank(out).ok
    from Bio import SeqIO
    rec = next(SeqIO.parse(out, "genbank"))
    assert len(rec.seq) == 1980 and set(str(rec.seq)) <= set("ACGTN")


def test_wrong_locus_length_corrected(tmp_path):
    p = tmp_path / "len.gbk"
    p.write_text(_gbk(GOOD_LOCUS.replace("1980", "2000"), ""))
    c = check_genbank(p)
    assert [x.kind for x in c.problems] == ["locus"]
    assert " 1980 bp" in c.write_fixed().read_text().split("\n")[0]


def _fastq(n: int) -> bytes:
    return b"".join(b"@r%d\nACGTACGT\n+\nIIIIIIII\n" % i for i in range(n))


def test_read_check_good_truncated_and_incomplete(tmp_path):
    good = tmp_path / "s_R1.fastq.gz"
    good.write_bytes(gzip.compress(_fastq(5000)))
    r = check_read_file(good)
    assert r.ok and r.reads == 5000
    cut = tmp_path / "cut.fastq.gz"
    cut.write_bytes(good.read_bytes()[:-200])
    assert not check_read_file(cut).ok and "cut short" in check_read_file(cut).message
    part = tmp_path / "part.fastq"
    part.write_bytes(_fastq(3) + b"@r3\nACGT\n")
    assert not check_read_file(part).ok
    joined = tmp_path / "joined.fastq.gz"          # two gzip members, as from `cat a.gz b.gz`
    joined.write_bytes(gzip.compress(_fastq(10)) + gzip.compress(_fastq(7)))
    assert check_read_file(joined).reads == 17


def test_verify_reads_skips_unchanged_files(tmp_path):
    f = tmp_path / "a.fastq"
    f.write_bytes(_fastq(4))
    cache = tmp_path / "cache.json"
    assert not verify_reads([str(f)], cache=cache)[0].cached
    assert verify_reads([str(f)], cache=cache)[0].cached
    f.write_bytes(_fastq(4) + b"@x\nA\n")             # changed: checked again, and fails
    r = verify_reads([str(f)], cache=cache)[0]
    assert not r.cached and not r.ok


def _summary(tmp_path, frac: float, cov: float, limit: float = 0):
    d = {"reads": {"read_file": {"R1": {"num_reads": 1000, "num_aligned_reads": int(1000 * frac),
                                        "fraction_aligned_reads": frac}}},
         "references": {"reference": {"chr": {"coverage_average": cov, "length": 4_000_000}}},
         "options": {"read_file": {"read_file_coverage_fold_limit": limit}}}
    p = tmp_path / "summary.json"
    p.write_text(json.dumps(d))
    return p


def test_qc_flags_low_mapping_and_coverage(tmp_path):
    assert run_qc(_summary(tmp_path, 0.99, 150)).ok
    q = run_qc(_summary(tmp_path, 0.40, 150))
    assert len(q.warnings) == 1 and "40%" in q.warnings[0]
    q = run_qc(_summary(tmp_path, 0.99, 9))
    assert len(q.warnings) == 1 and "coverage" in q.warnings[0]
    assert run_qc(_summary(tmp_path, 0.99, 10, limit=10)).ok    # user asked for ~10x
    assert run_qc(None).ok and run_qc(tmp_path / "missing.json").ok


def test_stray_source_and_odd_length_cds_fixed(tmp_path):
    feats = ('     gene            100..400\n                     /locus_tag="G1"\n'
             '     source          <500..>700\n                     /organism="x"\n'
             '     CDS             100..400\n                     /locus_tag="G1"\n'          # 301 bp: odd
             '     CDS             1000..1299\n                     /locus_tag="G2"\n'        # 300 bp: fine
             '     CDS             1400..1500\n                     /locus_tag="G3"\n'
             '                     /pseudo\n')                                                 # already pseudo
    p = tmp_path / "f.gbk"
    p.write_text(_gbk(GOOD_LOCUS, feats))
    c = check_genbank(p)
    assert sorted(x.kind for x in c.problems) == ["frame", "source"]
    text = c.write_fixed().read_text()
    assert "     misc_feature    <500..>700" in text and "     source " not in text
    g1 = text[text.index("     CDS             100..400"):text.index("     CDS             1000..1299")]
    assert "/pseudo" in g1
    assert text.count("/pseudo") == 2
    assert check_genbank(tmp_path / "f_breseqy.gbk").ok


def test_short_source_stretched(tmp_path):
    p = tmp_path / "s.gbk"
    p.write_text(_gbk(GOOD_LOCUS, '     source          1..1500\n                     /organism="x"\n'))
    c = check_genbank(p)
    assert [x.kind for x in c.problems] == ["source"]
    assert "     source          1..1980" in c.write_fixed().read_text()


def test_genbank_names_cleaned_and_unique_across_files(tmp_path):
    from breseqy.engine.genbank_check import check_reference
    a = tmp_path / "a.gbk"
    a.write_text(_gbk(GOOD_LOCUS, ""))
    b = tmp_path / "b.gbk"
    b.write_text(_gbk(GOOD_LOCUS.replace("chr1      ", "chr1|x     "), "") + _gbk(GOOD_LOCUS, ""))
    taken: set[str] = set()
    assert check_reference(a, taken).ok
    cb = check_reference(b, taken)
    assert [x.kind for x in cb.problems] == ["name", "name"]
    assert cb.names == ["chr1_x", "chr1_2"]
    text = cb.write_fixed().read_text()
    assert [l.split()[1] for l in text.split("\n") if l.startswith("LOCUS")] == ["chr1_x", "chr1_2"]


def test_fasta_checks_and_fix(tmp_path):
    from breseqy.engine.genbank_check import check_reference
    f = tmp_path / "ref.fasta"
    f.write_bytes(b">gi|49175990|ref|NC_000913.2| E. coli\r\nACGTRYACGT\r\nACGT\r\n>empty\r\n>plasmid one\r\nACGT\r\n"
                  b">plasmid dup\r\nGGCC\r\n")
    c = check_reference(f)
    kinds = sorted(x.kind for x in c.problems)
    assert kinds == ["bases", "empty", "line_endings", "name", "name"]
    assert c.names == ["NC_000913.2", "plasmid", "plasmid_2"]
    out = c.write_fixed()
    assert out.name == "ref_breseqy.fasta"
    text = out.read_text()
    assert text.startswith(">NC_000913.2 E. coli [was gi|49175990|ref|NC_000913.2|]\nACGTNNACGT\nACGT\n")
    assert ">empty" not in text and ">plasmid_2 dup [was plasmid]" in text
    assert check_reference(out).ok


def test_unmapped_analysis_finds_missing_plasmid(tmp_path):
    """Reads from a 'plasmid' absent from the reference are sized, assembled and reported."""
    import random
    from breseqy.report.unmapped import analyse, save
    rnd = random.Random(1)
    chrom = "".join(rnd.choice("ACGT") for _ in range(20000))
    plasmid = "".join(rnd.choice("ACGT") for _ in range(4000))
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "reference.fasta").write_text(">chr\n" + chrom + "\n")
    reads = []
    for i in range(1400):                                   # ~35x of the plasmid, 100 bp reads
        st = rnd.randrange(0, 3900)
        reads.append(plasmid[st:st + 100])
    for i in range(300):                                    # poly-G junk and chromosome bits that failed to map
        reads.append("G" * 60 + chrom[i * 40:i * 40 + 40])
    fq = tmp_path / "data" / "x_R1.unmatched.fastq"
    fq.write_text("".join(f"@{i}\n{r}\n+\n{'I' * len(r)}\n" for i, r in enumerate(reads)))
    f = analyse([fq], tmp_path / "data" / "reference.fasta")
    assert 3500 <= f.size_bp <= 4100
    assert 25 <= f.coverage <= 45
    assert f.contigs and len(f.contigs[0]) >= 3500
    assert "plasmid" in f.verdict(35.0)
    folder = save(tmp_path, f, 35.0)
    assert (folder / "x_R1.unmatched.fastq.gz").exists() and (folder / "README.txt").exists()
    assert (folder / "nonreference_contigs.fasta").read_text().startswith(">")
    assert analyse([fq]).size_bp > f.size_bp - 1            # without the reference, nothing is subtracted


def test_drive_info_kinds(tmp_path, monkeypatch):
    import breseqy.engine.inputs as inp
    mounts = [("/dev/disk3s1s1", "/", "apfs"), ("//me@server/lab", "/Volumes/lab", "smbfs"),
              ("/dev/disk9s1", "/Volumes/USBSTICK", "exfat")]
    monkeypatch.setattr(inp, "_is_internal", lambda mp: mp != "/Volumes/USBSTICK")
    assert inp.drive_info("/Users/x/reads.fq.gz", mounts).kind == "internal"
    net = inp.drive_info("/Volumes/lab/seq/reads.fq.gz", mounts)
    assert net.kind == "network" and "lab" in net.describe()
    assert inp.drive_info("/Volumes/USBSTICK/r.fq", mounts).kind == "external"
    cloud = inp.drive_info(inp.Path.home() / "Library/CloudStorage/GoogleDrive-me@x.edu/My Drive/r.fq", mounts)
    assert cloud.kind == "cloud" and cloud.volume == "GoogleDrive"
    src = tmp_path / "a.fq"
    src.write_bytes(b"@r\nACGT\n+\nIIII\n")
    out = inp.copy_files([str(src)], tmp_path / "copied")
    assert open(out[0], "rb").read() == src.read_bytes()


def test_swallowed_qualifiers_split(tmp_path):
    """Qualifiers pasted inside a valueless qualifier (the GSU prfB and /pseudo genes) are split back out."""
    from Bio import SeqIO
    feats = ('     CDS             100..399\n                     /locus_tag="G1"\n'
             '                     /pseudo\n'                                                  # fine as it is
             '                     /note="see /product below"\n'                               # not valueless
             '     CDS             complement(1000..1299)\n                     /locus_tag="G2"\n'
             '                     /ribosomal_slippage="/transl_table=11 /product=""peptide\n'
             '                     chain release factor 2"\n'
             '                     /protein_id="AAR1.1"\n'
             '     gene            1500..1600\n                     /locus_tag="G3"\n'
             '                     /pseudo="/standard_name=""gene"\n')
    p = tmp_path / "sw.gbk"
    p.write_text(_gbk(GOOD_LOCUS, feats))
    c = check_genbank(p, genetic_code=4)
    assert sorted(x.kind for x in c.problems) == ["genetic_code", "swallowed"]
    assert "2 features have qualifiers stuck" in c.problems[0].message
    assert "1 CDS doesn’t name" in c.problems[1].message          # G1 only: G2's own /transl_table counts
    text = c.write_fixed().read_text()
    assert ('                     /ribosomal_slippage\n                     /transl_table=11\n'
            '                     /product="peptide chain release factor 2"\n'
            '                     /protein_id="AAR1.1"\n') in text
    assert '                     /pseudo\n                     /standard_name="gene"\n' in text
    assert text.count("/transl_table=") == 2 and text.count("/transl_table=4") == 1
    q = {f.qualifiers["locus_tag"][0] + f.type: f.qualifiers for f in SeqIO.read(c.fixed_path(), "genbank").features}
    assert q["G1CDS"]["transl_table"] == ["4"] and q["G1CDS"]["note"] == ["see /product below"]
    assert q["G2CDS"]["product"] == ["peptide chain release factor 2"] and q["G2CDS"]["transl_table"] == ["11"]
    assert q["G2CDS"]["ribosomal_slippage"] == [""] and q["G3gene"]["pseudo"] == [""]
    assert q["G3gene"]["standard_name"] == ["gene"]
    assert check_genbank(c.fixed_path(), genetic_code=4).ok
    # reports made from the unfixed original read them too
    from breseqy.report.reference import load_genbank
    g = {f.locus_tag: f for f in load_genbank(p, default_table=4).features["chr1"]}
    assert g["G2"].product == "peptide chain release factor 2" and g["G2"].transl_table == 11
    assert g["G3"].pseudo and g["G1"].transl_table == 4
