"""Report logic on a tiny synthetic genome (no breseq run needed)."""
from breseqy.report.effects import build_events
from breseqy.report.gd import parse_gd
from breseqy.report.reference import load_gff3
from breseqy.report.report import rank_events

# 300 bp genome: CDS geneA at 101..190 (+), ATG AAA ... TAA
CDS = "ATG" + "AAA" * 10 + "GGC" * 10 + "CTG" * 8 + "TAA"   # 90 bp
SEQ = "C" * 100 + CDS + "T" * 110


def _write(tmp_path, gd_lines):
    gff = tmp_path / "reference.gff3"
    gff.write_text("##gff-version 3\n##sequence-region\tchr\t1\t300\n"
                   "chr\t.\tCDS\t101\t190\t.\t+\t0\tAlias=A_1;ID=A_1;Name=geneA;Note=test protein\n"
                   f"##FASTA\n>chr\n{SEQ}\n")
    gd = tmp_path / "annotated.gd"
    gd.write_text("#=GENOME_DIFF\t1.0\n" + "\n".join(gd_lines) + "\n")
    return parse_gd(gd), load_gff3(gff)


def test_ranking_groups(tmp_path):
    gd, ref = _write(tmp_path, [
        "SNP\t1\t.\tchr\t104\tT",           # AAA->TAA : nonsense at aa 2
        "SNP\t2\t.\tchr\t134\tC",           # GGC->CGC : G12R missense
        "SNP\t3\t.\tchr\t136\tT",           # GGC->GGT : silent
        "SNP\t4\t.\tchr\t60\tA",            # 41 bp upstream of geneA start
        "INS\t5\t.\tchr\t250\tT\trepeat_seq=T\trepeat_ref_copies=110\trepeat_new_copies=111",
        "DEL\t6\t.\tchr\t107\t1",           # frameshift in geneA, not a repeat
    ])
    muts, _ = build_events(gd, ref)
    ranked = rank_events(muts)
    order = [(e.key, e.extra["tier"]) for e in ranked]
    assert order == [("SNP_1", 1), ("DEL_6", 1), ("SNP_2", 1), ("SNP_4", 2), ("SNP_3", 3), ("INS_5", 4)]
    by = {e.key: e for e in ranked}
    assert by["SNP_1"].extra["tier_reason"] == "new stop codon in geneA"
    assert by["SNP_2"].extra["tier_reason"] == "G12R in geneA"
    assert by["SNP_4"].extra["tier_reason"] == "41 bp upstream of geneA"
    assert all(by[k].extra.get("headline") for k in ("SNP_1", "DEL_6", "SNP_2", "SNP_4"))
    assert not by["SNP_3"].extra.get("headline") and not by["INS_5"].extra.get("headline")


def test_repeat_run_frameshift_goes_to_sequencing_errors(tmp_path):
    gd, ref = _write(tmp_path, [
        "DEL\t1\t.\tchr\t104\t3\trepeat_seq=A\trepeat_ref_copies=30\trepeat_new_copies=27",
    ])
    (e,) = rank_events(build_events(gd, ref)[0])
    assert e.extra["tier"] == 4 and "A run 30→27" in e.extra["tier_reason"]


def test_insertion_readthrough_and_knockout(tmp_path):
    """IS copy with a + strand transposase, inserted (same orientation) into geneB (+).
    The transposase points into geneB's 3' part -> 'up'; geneC (-) gets nothing."""
    import random
    random.seed(1)
    rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n)).replace("TAA", "TCA").replace("TAG", "TCG").replace("TGA", "TCA")
    is_copy = rnd(50) + "ATG" + rnd(600) + "TAA" + rnd(50)      # 706 bp element, tnp 51..656
    left = rnd(1500)
    geneB = "ATG" + rnd(897) + "TAA"                          # 903 bp
    tail = rnd(1500)
    genome = left + is_copy + rnd(500) + geneB + tail
    L = len(genome)
    b0 = 1500 + 706 + 500                                     # geneB start-1 (0-based)
    gff = tmp_path / "reference.gff3"
    gff.write_text("##gff-version 3\n" f"##sequence-region\tchr\t1\t{L}\n"
                   f"chr\t.\trepeat_region\t1501\t2206\t.\t+\t.\tID=IS1;Name=ISTest1;Note=ISTest1\n"
                   f"chr\t.\tCDS\t1552\t2157\t.\t+\t0\tAlias=TNP;ID=TNP;Name=tnpA;Note=transposase of ISTest1\n"
                   f"chr\t.\tCDS\t{b0 + 1}\t{b0 + 903}\t.\t+\t0\tAlias=B_1;ID=B_1;Name=geneB;Note=target\n"
                   f"##FASTA\n>chr\n{genome}\n")
    site = b0 + 301                                           # inside geneB, codon ~100
    gd = tmp_path / "annotated.gd"
    gd.write_text("#=GENOME_DIFF\t1.0\n" f"MOB\t1\t.\tchr\t{site}\tISTest1\t1\t4\n")
    from breseqy.report.gd import parse_gd as pg
    muts, _ = build_events(pg(gd), load_gff3(gff))
    (e,) = muts
    c = e.extra["construct"]
    assert [f.label for f in c.features if f.role == "insert"] == ["tnpA"]
    ups = [f for f in c.findings if f.effect == "up"]
    assert ups and ups[0].gene == "geneB" and "3′ part of geneB" in ups[0].text
    assert "may increase expression of geneB" in e.sentence
    assert rank_events([e])[0].extra["tier"] == 1   # still a gene disruption first


def test_link_into_breseq_index_is_idempotent(tmp_path):
    from breseqy.report.report import figure_pages, link_into_breseq_index
    out = tmp_path / "output"
    out.mkdir()
    page = ('<a href="output.gd">genome diff</a> | \n<a href="log.txt">command line log</a>\n'
            '</td></tr></table>\n<p>caf\xe9</p>\n')
    idx = out / "index.html"
    idx.write_bytes(page.encode("latin-1"))
    rep = tmp_path / "breseqy_report"
    pages = figure_pages([], [])
    for _ in range(2):
        assert link_into_breseq_index(idx, rep, pages, rep / "report.html")
    text = idx.read_bytes().decode("latin-1")
    assert text.count("breseqy figures:") == 1
    for slug in ("protein", "intergenic", "junctions", "other"):
        assert f'href="../breseqy_report/figures_{slug}.html"' in text
    assert text.index("breseqy figures:") > text.index("</td></tr></table>")
    assert "caf\xe9" in text


def test_gff_same_id_far_apart_stays_separate(tmp_path):
    """IS copies sharing a locus_tag must not merge into one chromosome-sized gene."""
    from breseqy.report.reference import load_gff3
    rows = [
        ("CDS", 1000, 2000, "+", "ISX"), ("CDS", 500000, 501000, "-", "ISX"),   # two IS copies
        ("CDS", 3000, 3400, "+", "SPLIT"), ("CDS", 3400, 3900, "+", "SPLIT"),  # one gene in two pieces
        ("CDS", 9900, 10000, "+", "ORI"), ("CDS", 1, 50, "+", "ORI"),         # spans the origin
    ]
    gff = "##gff-version 3\n##sequence-region\tchr\t1\t10000\n" + "".join(
        f"chr\t.\t{t}\t{s}\t{e}\t.\t{st}\t0\tID={i};Alias={i}\n" for t, s, e, st, i in rows)
    p = tmp_path / "reference.gff3"
    p.write_text(gff.replace("10000\n", "1000000\n", 1).replace("\t9900\t10000\t", "\t999900\t1000000\t"))
    feats = {(f.locus_tag, f.start, f.end) for f in load_gff3(p).features["chr"]}
    assert ("ISX", 1000, 2000) in feats and ("ISX", 500000, 501000) in feats
    assert ("SPLIT", 3000, 3900) in feats
    assert ("ORI", 999900, 50) in feats
    assert len(feats) == 4


def test_run_reference_prefers_original_genbank(tmp_path):
    import json
    from breseqy.report.reference import find_run_reference
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "reference.gff3").write_text("##gff-version 3\n")
    assert find_run_reference(tmp_path) == tmp_path / "data" / "reference.gff3"
    gbk = tmp_path / "ref.gbk"
    gbk.write_text("LOCUS       x\n")
    (tmp_path / "breseqy_run.json").write_text(json.dumps({"config": {"references": [str(gbk)]}}))
    assert find_run_reference(tmp_path) == gbk
    gbk.unlink()   # moved or deleted: fall back to breseq's copy
    assert find_run_reference(tmp_path) == tmp_path / "data" / "reference.gff3"
