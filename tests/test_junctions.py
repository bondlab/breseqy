"""Junction patterns (A4): inversions, tandem duplications, plasmid/contig insertions and
single junctions between replicons, each from a synthetic GenomeDiff."""
import random

import pytest

from breseqy.report.draw import event_svg
from breseqy.report.effects import build_events
from breseqy.report.gd import parse_gd
from breseqy.report.reference import load_gff3

rng = random.Random(3)
CHR = "".join(rng.choice("ACGT") for _ in range(20_000)).replace("TAA", "TCA").replace("TAG", "TCG").replace("TGA", "TCA")
PX = "".join(rng.choice("ACGT") for _ in range(3_000))
GENES = [("chr", 4_801, 5_400, "+", "invA"), ("chr", 10_501, 11_100, "+", "dupB"), ("chr", 14_701, 15_300, "+", "hitC"),
         ("chr", 16_501, 17_400, "-", "hitD"), ("pX", 101, 700, "+", "repX")]


def _run(tmp_path, jcs, **kw):
    gff = tmp_path / "reference.gff3"
    gff.write_text("##gff-version 3\n##sequence-region\tchr\t1\t20000\n##sequence-region\tpX\t1\t3000\n"
                   + "".join(f"{s}\t.\tCDS\t{a}\t{b}\t.\t{st}\t0\tID={n};Alias={n};Name={n}\n" for s, a, b, st, n in GENES)
                   + f"##FASTA\n>chr\n{CHR}\n>pX\n{PX}\n")
    gd = tmp_path / "output.gd"
    gd.write_text("#=GENOME_DIFF\t1.0\n" + "".join(
        f"JC\t{i}\t.\t{a}\t{p}\t{s}\t{b}\t{q}\t{t}\t0\tside_1_redundant=0\tside_2_redundant=0\tfrequency=1\n"
        for i, (a, p, s, b, q, t) in enumerate(jcs, 1)))
    ref = load_gff3(gff)
    _, other = build_events(parse_gd(gd), ref, **kw)
    for e in other:
        assert "<svg" in event_svg(e, ref, header=True)          # every pattern can be drawn
    return other


def test_inversion_from_two_junctions(tmp_path):
    (ev,) = _run(tmp_path, [("chr", 5_000, -1, "chr", 8_000, -1), ("chr", 5_001, 1, "chr", 8_001, 1)])
    assert (ev.category, ev.start, ev.end, ev.assigned) == ("inversion", 5_001, 8_000, False)
    assert ev.title == "Inversion 3,000 bp"
    assert "disrupting invA" in ev.sentence and "one at each end" in ev.sentence
    hit = next(h for h in ev.genes if h.feature.label == "invA")
    assert hit.relation == "partial" and hit.protein.kind == "interrupted"


@pytest.mark.parametrize("ratio,phrase", [(2.05, "2.0× the average, which supports a duplication"),
                                          (1.0, "isn't raised (1.0× the average)"),
                                          (None, "wasn't checked")])
def test_tandem_duplication_checked_against_coverage(tmp_path, ratio, phrase):
    seen = []
    cov = (lambda s, a, b: seen.append((s, a, b)) or ratio) if ratio is not None else None
    (ev,) = _run(tmp_path, [("chr", 10_000, 1, "chr", 12_000, -1)], coverage=cov)
    assert (ev.category, ev.start, ev.end, ev.extra["copies"]) == ("amplification", 10_000, 12_000, 2)
    assert ev.title == "Tandem duplication 2,001 bp (1 genes)"
    assert phrase in ev.sentence and "Inferred from a new-junction item" in ev.sentence
    assert seen == ([("chr", 10_000, 12_000)] if ratio is not None else [])
    (h,) = ev.genes
    assert h.feature.label == "dupB" and h.protein.kind == "amplified"


def test_origin_junction_is_not_a_duplication(tmp_path):
    (ev,) = _run(tmp_path, [("chr", 1, 1, "chr", 20_000, -1)])
    assert ev.category == "junction"


def test_whole_plasmid_integration(tmp_path):
    # chromosome ...15000][pX 1200 → 3000, 1 → 1199][15001... (Campbell-style, plasmid opened at 1200)
    (ev,) = _run(tmp_path, [("chr", 15_000, -1, "pX", 1_200, 1), ("pX", 1_199, -1, "chr", 15_001, 1)])
    assert (ev.category, ev.seq_id, ev.start) == ("insertion", "chr", 15_000)
    assert ev.extra["insert_whole"] and ev.extra["element_length"] == 3_000
    assert ev.title == "pX inserted in hitC"
    assert "All of pX (3,000 bp) appears to be joined into chr" in ev.sentence
    assert "co-integrate" in ev.sentence and "interrupted after amino acid" in ev.sentence


def test_contig_from_junction_only_reference(tmp_path):
    # contig_1 isn't in the reference: it was given with -s (e.g. unmapped_reads/nonreference_contigs.fasta)
    jcs = [("chr", 17_000, -1, "contig_1", 1, 1), ("contig_1", 1_885, -1, "chr", 17_004, 1)]
    (ev,) = _run(tmp_path, jcs, junction_only=frozenset({"contig_1"}))
    assert ev.category == "insertion" and ev.extra["insert_kind"] == "contig"
    assert ev.extra["insert_range"] == (1, 1_885) and ev.extra["element_length"] == 1_885
    assert "Part of contig_1 (1–1,885, 1,885 bp) appears to be inserted at chr:17,000" in ev.sentence
    assert "junction-only references" in ev.sentence and ev.title == "contig_1 inserted in hitD"


def test_reverse_orientation_insert_of_part_of_plasmid(tmp_path):
    # chr ...15000][revcomp pX 2000..2600][15001...
    (ev,) = _run(tmp_path, [("chr", 15_000, -1, "pX", 2_600, -1), ("pX", 2_000, 1, "chr", 15_001, 1)])
    assert ev.extra["insert_range"] == (2_000, 2_600) and ev.extra["element_strand"] == -1
    assert not ev.extra["insert_whole"] and "Part of pX (2,000–2,600, 601 bp)" in ev.sentence


def test_single_junctions_described_by_what_they_join(tmp_path):
    evs = _run(tmp_path, [("chr", 3_000, -1, "pX", 500, 1),               # chromosome ↔ plasmid, one end
                          ("chr", 6_000, -1, "contig_9", 40, 1),          # ↔ junction-only contig
                          ("chr", 12_500, 1, "chr", 18_000, 1)],          # (+,+): one end of an inversion
               junction_only=frozenset({"contig_9"}))
    by = {e.start: e for e in evs}
    assert by[3_000].extra["link"] == "replicon" and "co-integrate" in by[3_000].sentence
    assert by[3_000].title == "New junction chr ↔ pX"
    assert by[6_000].extra["link"] == "contig" and "contig_9 is one of the extra sequences" in by[6_000].sentence
    assert by[12_500].extra["link"] == "flipped" and "one end of an inversion of the 5,500 bp" in by[12_500].sentence
    assert all(e.category == "junction" for e in evs)
