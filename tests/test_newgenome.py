"""New genome (build a GenBank of the sequenced strain): every mutation type on a synthetic genome,
applied with the bundled gdtools APPLY and checked base by base and feature by feature."""
import json
import random
import warnings

import pytest

from breseqy.engine.genbank_check import check_reference
from breseqy.engine.locate import find_engine
from breseqy.engine.newgenome import build, check_result, collect, default_output
from breseqy.report.reference import revcomp

rng = random.Random(11)


def _rnd(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _orf(codons):
    return "ATG" + "".join(rng.choice(["GCT", "GAA", "CTG", "AAA", "GGC", "TCC", "CGT", "ACC"]) for _ in range(codons)) + "TAA"


CHR = list(_rnd(20_000))
for pos, s in [(1001, _orf(199)), (3001, _orf(149)), (5001, _orf(99)), (12001, _orf(149)), (15001, _orf(149))]:
    CHR[pos - 1:pos - 1 + len(s)] = list(s)
IS = _rnd(50) + _orf(299) + _rnd(50)                     # 1,003-bp element at 8001..9003
CHR[8000:9003] = list(IS)
CHR = "".join(CHR)
PX = _rnd(3_000)


def _gb(name, seq, feats):
    origin = "".join(f"{i + 1:>9} " + " ".join(seq[i + j:i + j + 10].lower() for j in range(0, 60, 10)) + "\n"
                     for i in range(0, len(seq), 60))
    return (f"LOCUS       {name:<16}{len(seq):>11} bp    DNA     circular BCT 01-JAN-2026\nDEFINITION  test {name}.\n"
            f"COMMENT     Original comment.\nFEATURES             Location/Qualifiers\n     source          1..{len(seq)}\n"
            + "".join(f"     {k:<16}{loc}\n" + "".join(f"                     {q}\n" for q in qs) for k, loc, qs in feats)
            + f"ORIGIN\n{origin}//\n")


def _cds(tag, a, b, *extra):
    from breseqy.report.reference import translate
    prot = translate(CHR[a - 1:b], to_stop=True).rstrip("*")
    return [("gene", f"{a}..{b}", [f'/locus_tag="{tag}"']),
            ("CDS", f"{a}..{b}", [f'/locus_tag="{tag}"', "/transl_table=11", f'/product="protein {tag}"', *extra,
                                  f'/translation="{prot}"'])]


FEATS = (_cds("T_A", 1001, 1603) + _cds("T_B", 3001, 3453) + _cds("T_C", 5001, 5303)
         + [("misc_feature", "5100..5200", ['/locus_tag="T_C"', '/note="signal peptide of a long protein whose '
                                            'description wraps onto a second line"'])]
         + [("CDS", "<6001..>6033", ['/locus_tag="T_F"', '/product="fragment"'])]
         + [("repeat_region", "8001..9003", ['/mobile_element="insertion sequence:ISXyz1"', '/rpt_family="ISXyz1"'])]
         + _cds("T_IS", 8051, 8953, '/note="ISXyz1 transposase"')
         + _cds("T_D", 12001, 12453) + _cds("T_E", 15001, 15453))

GD = ["SNP\t1\t.\tchr\t1029\tA",                                   # missense in T_A
      "DEL\t2\t.\tchr\t3101\t1",                                   # frameshift in T_B
      "DEL\t3\t.\tchr\t4900\t600",                                 # removes T_C and its misc_feature
      "INS\t4\t.\tchr\t7000\tGGGGGGGGGG\trepeat_seq=G\trepeat_ref_copies=1\trepeat_new_copies=11",
      "SUB\t5\t.\tchr\t7500\t50\tCTCGAG",                          # markerless-deletion scar
      "MOB\t6\t.\tchr\t10000\tISXyz1\t1\t5",
      "AMP\t7\t.\tchr\t11900\t700\t2",
      "INV\t8\t.\tchr\t15200\t2000",                               # breakpoint inside T_E
      "SNP\t9\t.\tchr\t17000\tA\tfrequency=0.4",                   # polymorphism: never applied
      # an IS insertion breseq left as two junctions (one side in the IS copy): 5-bp target duplication
      "JC\t20\t.\tchr\t18000\t-1\tchr\t8001\t1\t0\tside_1_redundant=0\tside_2_redundant=1\tfrequency=1",
      "JC\t21\t.\tchr\t9003\t-1\tchr\t17996\t1\t0\tside_1_redundant=1\tside_2_redundant=0\tfrequency=1"]


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    run = tmp_path_factory.mktemp("run")
    (run / "output").mkdir()
    ref = run / "ref.gbk"
    ref.write_text(_gb("chr", CHR, FEATS) + _gb("pX", PX, []))
    (run / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\n#=TITLE\tS1\n" + "\n".join(GD) + "\n")
    (run / "breseqy_run.json").write_text(json.dumps({"config": {"references": [str(ref)], "reads": [],
                                                                 "options": {}, "threads": 2}}))
    plan = collect(run)
    res = build(plan, default_output(plan), find_engine())
    from Bio import SeqIO
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        recs = {r.name: r for r in SeqIO.parse(str(res.path), "genbank")}
    return plan, res, recs


def _feats(rec, tag, kind=None):
    return [f for f in rec.features if (f.qualifiers.get("locus_tag") or [""])[0] == tag and (kind is None or f.type == kind)]


def test_what_is_applied(built):
    plan, res, _ = built
    by = {c.key: c for c in plan.changes}
    assert not by["SNP_9"].applicable and "polymorphism (40% of reads)" in by["SNP_9"].why_not
    assert by["INS_4"].applicable and not by["INS_4"].enabled and by["INS_4"].homopolymer      # tickbox, off
    ins = next(c for c in plan.changes if c.source == "inferred")
    assert ins.enabled and ins.major and ins.inserted.length == 1003
    assert sorted(c.key for c in res.applied) == sorted(["SNP_1", "DEL_2", "DEL_3", "SUB_5", "MOB_6", "AMP_7", "INV_8",
                                                         ins.key])
    assert {c.key: c.major for c in plan.changes if c.source == "breseq" and c.applicable} == {
        "SNP_1": False, "DEL_2": False, "DEL_3": True, "INS_4": False, "SUB_5": True, "MOB_6": True,
        "AMP_7": True, "INV_8": True}


def test_sequence(built):
    _, res, recs = built
    new = str(recs["chr"].seq)
    assert len(new) == 20_000 + 0 - 1 - 600 - 44 + 1008 + 700 + 0 + 1008
    assert res.lengths["chr"] == (20_000, len(new)) and len(recs["pX"].seq) == 3_000
    # the inferred insertion: ...18000] + IS + target duplication 17996..18000 + [18001...
    site = CHR[17_990:18_000]
    i = new.index(site + IS)
    assert new[i + 10 + len(IS):i + 10 + len(IS) + 5 + 20] == CHR[17_995:18_000] + CHR[18_000:18_020]


def test_features_restored_and_noted(built):
    _, res, recs = built
    chr_ = recs["chr"]
    q = {k for f in chr_.features for k in f.qualifiers}
    assert not q & {"accession", "phase", "type", "name"}                  # APPLY's additions gone
    assert not any(f.qualifiers.get("product") == ["0"] for f in chr_.features)
    (a,) = _feats(chr_, "T_A", "CDS")                                      # missense: new translation, no note
    from breseqy.report.reference import translate
    assert a.qualifiers["translation"][0][1:] == translate(str(a.extract(chr_.seq)), to_stop=True).rstrip("*")[1:]
    assert "pseudo" not in a.qualifiers and "note" not in a.qualifiers
    for f in _feats(chr_, "T_B"):                                         # frameshift: /pseudo + note
        assert "pseudo" in f.qualifiers and "disrupted by" in f.qualifiers["note"][-1]
    assert "T_B" in res.disrupted
    assert not _feats(chr_, "T_C")                                        # deleted, and listed at the scar
    scar = [f for f in chr_.features if f.type == "misc_feature" and "600 bp deleted" in str(f.qualifiers.get("note"))]
    assert len(scar) == 1 and "T_C (CDS)" in scar[0].qualifiers["note"][0]
    (frag,) = _feats(chr_, "T_F")                                         # partial ends kept, no false /pseudo
    assert str(frag.location).startswith("[<") and ">" in str(frag.location) and "pseudo" not in frag.qualifiers
    tags = {(f.qualifiers.get("locus_tag") or [""])[0] for f in chr_.features}
    assert {"T_IS", "T_IS_ins1", "T_IS_ins2", "T_D", "T_D_dup1"} <= tags   # MOB, inferred IS and AMP copies
    for f in _feats(chr_, "T_IS_ins2") + _feats(chr_, "T_D_dup1"):
        assert f.qualifiers["note"][-1].startswith("breseqy: ")
    e = _feats(chr_, "T_E", "CDS")[0]                                     # split by the inversion
    assert "pseudo" in e.qualifiers and "Inversion 2,000 bp" in e.qualifiers["note"][-1]
    notes = [n for f in chr_.features for n in f.qualifiers.get("note", []) if n.startswith("breseqy:")]
    assert any("inserted here" in n and "inferred from new junctions" in n for n in notes)
    assert not any("1029" in n or "+GGGG" in n for n in notes)            # no notes for SNPs or small changes


def test_file_level(built):
    _, res, recs = built
    assert list(recs) == ["chr", "pX"]                                    # names kept, so Compare still works
    c = " ".join(recs["chr"].annotations["comment"].split())
    assert c.startswith("Original comment.") and "Made with breseqy" in c and "Polymorphisms were not applied" in c
    assert recs["chr"].description.startswith("test chr")
    assert check_reference(res.path, set()).ok
    rows = res.path.with_suffix(".changes.tsv").read_text().splitlines()
    assert len(rows) == 1 + len(res.applied)


def test_check_result(tmp_path):
    (tmp_path / "output").mkdir()
    (tmp_path / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\n" + "\n".join([
        "SNP\t1\t.\tchr\t100\tA\tfrequency=0.3",
        "JC\t2\t.\tchr\t1\t1\tchr\t20000\t-1\t0\tignore=CIRCULAR_CHROMOSOME",
        "MC\t3\t.\tchr\t500\t900\t0\t0"]) + "\n")
    r = check_result(tmp_path)
    assert r.clean and r.polymorphisms == 1 and len(r.missing) == 1 and "Clean" in r.summary()
    (tmp_path / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\nDEL\t1\t.\tchr\t300\t2\n"
                                                   "JC\t2\t.\tchr\t50\t-1\tchr\t900\t1\t0\n")
    r = check_result(tmp_path)
    assert not r.clean and r.mutations == ["DEL chr:300"] and len(r.junctions) == 1


def test_placement(tmp_path):
    """Contig joined at both ends is placed (with its sequence); one-ended contigs stay separate, with a note."""
    from breseqy.engine.newgenome import ExtraSeq, Plan, placed_changes
    ref = tmp_path / "ref.gbk"
    ref.write_text(_gb("chr", CHR, FEATS))
    c1, c2, c3 = _rnd(900), _rnd(500), _rnd(400)
    place = tmp_path / "run" / "new_genome" / "placement"
    (place / "output").mkdir(parents=True)
    fasta = tmp_path / "dna_to_place.fasta"
    fasta.write_text(f">c1\n{c1}\n>c2\n{c2}\n>c3\n{c3}\n")
    (place / "breseqy_run.json").write_text(json.dumps({"config": {"references": [str(ref)], "reads": [],
                                                                   "options": {"junction_only_reference": [str(fasta)]}}}))
    (place / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\n" + "\n".join([
        # c1 between chr 19000 and 19001 (forward): ...19000][c1 1..900][19001...
        "JC\t1\t.\tchr\t19000\t-1\tc1\t1\t1\t0\tside_1_redundant=0\tside_2_redundant=0\tfrequency=1",
        "JC\t2\t.\tc1\t900\t-1\tchr\t19001\t1\t0\tside_1_redundant=0\tside_2_redundant=0\tfrequency=1",
        # c2: one end only; c3: only into a repeat
        "JC\t3\t.\tchr\t2000\t-1\tc2\t500\t-1\t0\tside_1_redundant=0\tside_2_redundant=0\tfrequency=1",
        "JC\t4\t.\tchr\t8500\t-1\tc3\t1\t1\t0\tside_1_redundant=1\tside_2_redundant=0\tfrequency=1"]) + "\n")
    plan = Plan(tmp_path / "run", "S1", [ref], [], [ExtraSeq(n, s, "contig", "from unmatched reads")
                                                    for n, s in (("c1", c1), ("c2", c2), ("c3", c3))], [], {})
    (ch,) = placed_changes(plan, place)
    assert ch.source == "contig" and ch.inserted.name == "c1" and ch.inserted.length == 900
    assert ch.records[0].type == "INS" and ch.records[0].values[1:] == [19000, c1]
    assert [x.name for x in plan.extras if x.enabled] == ["c2", "c3"]
    c2x, c3x = plan.extras[1], plan.extras[2]
    assert "its base 500 joins chr:2,000" in c2x.note and "not enough to place it" in c2x.note
    assert "inside a repeat" in c3x.note


def test_reverse_insertion_keeps_junction_orientation(tmp_path):
    """The IS goes in the way the junctions say, even when its gene points the other way in the report."""
    (tmp_path / "output").mkdir()
    ref = tmp_path / "ref.gbk"
    ref.write_text(_gb("chr", CHR, FEATS))
    (tmp_path / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\n" + "\n".join([
        "JC\t1\t.\tchr\t19500\t-1\tchr\t9003\t-1\t0\tside_1_redundant=0\tside_2_redundant=1\tfrequency=1",
        "JC\t2\t.\tchr\t8001\t1\tchr\t19496\t1\t0\tside_1_redundant=1\tside_2_redundant=0\tfrequency=1"]) + "\n")
    (tmp_path / "breseqy_run.json").write_text(json.dumps({"config": {"references": [str(ref)], "reads": [],
                                                                      "options": {}}}))
    plan = collect(tmp_path)
    res = build(plan, tmp_path / "out.gbk", find_engine())
    from Bio import SeqIO
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        new = str(next(SeqIO.parse(str(res.path), "genbank")).seq)
    assert CHR[19_480:19_500] + revcomp(IS) + CHR[19_495:19_520] in new
    assert any(f.qualifiers.get("locus_tag") == ["T_IS_ins1"] and f.location.strand == -1
               for f in next(SeqIO.parse(str(res.path), "genbank")).features if f.type == "CDS")
