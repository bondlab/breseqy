"""Each gene is translated with its own genetic code (/transl_table)."""
import pytest

from breseqy.report.effects import build_events
from breseqy.report.gd import parse_gd
from breseqy.report.reference import load_gff3, translate

# 36 bp gene at 101..136 (+):  M  K  K  K  W  G  G  S  L  L  L  stop
#                             ATG AAA AAA AAA TGA GGC GGC TCA CTG CTG CTG TAA
# In table 4 (Mycoplasma/Spiroplasma) TGA is Trp; in table 11 it is a stop.
CDS = "ATG" + "AAA" * 3 + "TGA" + "GGC" * 2 + "TCA" + "CTG" * 3 + "TAA"
SEQ = "C" * 100 + CDS + "T" * 164          # 300 bp


def _load(tmp_path, table, gd_lines=(), start="ATG"):
    gff = tmp_path / "reference.gff3"
    seq = SEQ[:100] + start + SEQ[103:]
    gff.write_text("##gff-version 3\n##sequence-region\tchr\t1\t300\n"
                   "chr\t.\tCDS\t101\t136\t.\t+\t0\tAlias=G_1;ID=G_1;Name=geneM;Note=test protein;"
                   f"transl_table={table}\n##FASTA\n>chr\n{seq}\n")
    gd = tmp_path / "annotated.gd"
    gd.write_text("#=GENOME_DIFF\t1.0\n" + "\n".join(gd_lines) + "\n")
    return parse_gd(gd), load_gff3(gff)


def _protein_changes(tmp_path, table, gd_lines):
    gd, ref = _load(tmp_path, table, gd_lines)
    muts, _ = build_events(gd, ref)
    return {e.key: e.genes[0].protein for e in muts}


def test_translate_uses_table():
    assert translate("ATGTGATAA") == "M**"                # standard bacterial code (11)
    assert translate("ATGTGATAA", table=4) == "MW*"
    assert translate("ATGTGAAAATAA", to_stop=True, table=11) == "M*"
    assert translate("ATGTGAAAATAA", to_stop=True, table=4) == "MWK*"
    assert translate("ATGTGATAA", table=999) == "M**"     # unknown code number: fall back to 11


def test_table4_gene_is_full_length(tmp_path):
    _, ref = _load(tmp_path, 4)
    (f,) = ref.features["chr"]
    assert f.transl_table == 4
    assert ref.protein(f) == "MKKKWGGSLLL"
    _, ref11 = _load(tmp_path, 11)
    assert ref11.protein(ref11.features["chr"][0]) == "MKKK*GGSLLL"   # TGA read as an internal stop


@pytest.mark.parametrize("start", ["GTG", "TTG", "TTA"])
def test_alternative_start_is_met(tmp_path, start):
    _, ref = _load(tmp_path, 4, start=start)
    assert ref.protein(ref.features["chr"][0]) == "MKKKWGGSLLL"


def test_table4_mutations(tmp_path):
    pc = _protein_changes(tmp_path, 4, [
        "SNP\t1\t.\tchr\t123\tG",     # TCA -> TGA: Ser8Trp in table 4 (a stop in table 11)
        "SNP\t2\t.\tchr\t114\tC",     # TGA -> TCA: Trp5Ser
        "SNP\t3\t.\tchr\t104\tT",     # AAA -> TAA: still a real stop in table 4
    ])
    assert pc["SNP_1"].kind == "missense" and pc["SNP_1"].label == "S8W"
    assert pc["SNP_1"].ref_len == pc["SNP_1"].new_len == 11
    assert pc["SNP_2"].kind == "missense" and pc["SNP_2"].label == "W5S"
    assert pc["SNP_3"].kind == "nonsense" and pc["SNP_3"].label == "K2*"


def test_same_gene_read_with_table11(tmp_path):
    """Control: with the bacterial code the internal TGA is a stop, so the calls change."""
    pc = _protein_changes(tmp_path, 11, [
        "SNP\t1\t.\tchr\t123\tG",     # TCA -> TGA lies after the (table 11) stop: no change
        "SNP\t2\t.\tchr\t114\tC",     # TGA -> TCA removes that stop
    ])
    assert pc["SNP_1"].kind == "synonymous"
    assert pc["SNP_2"].kind == "stop_lost"


def _gbk(tmp_path, *cds, name="ref.gbk"):
    """GenBank text for SEQ with the given CDS blocks (lines after the feature key)."""
    seq = SEQ.lower()
    lines = [seq[i:i + 60] for i in range(0, len(seq), 60)]
    origin = "".join(f"{i * 60 + 1:>9} {' '.join(l[j:j + 10] for j in range(0, len(l), 10))}\n"
                     for i, l in enumerate(lines))
    feats = "".join(f"     CDS             {loc}\n" + "".join(f"                     {q}\n" for q in quals)
                    for loc, *quals in cds)
    path = tmp_path / name
    path.write_text("LOCUS       chr                      300 bp    DNA     circular BCT 01-JAN-2026\n"
                    "FEATURES             Location/Qualifiers\n     source          1..300\n"
                    f"{feats}ORIGIN\n{origin}//\n")
    return path


def test_genbank_transl_table(tmp_path):
    from breseqy.report.reference import load_genbank
    gbk = _gbk(tmp_path, ("101..136", '/locus_tag="G_1"', "/transl_table=4"),
               ("complement(200..235)", '/locus_tag="G_2"', "/transl_table=junk"))
    a, b = load_genbank(gbk).features["chr"]
    assert (a.transl_table, b.transl_table) == (4, 11)


# ------------------------------------------------ Advanced › Reference › Always use genetic code
def test_schema_option():
    from breseqy.engine.schema import load_schema
    s = load_schema()
    o = s.get("genetic_code")
    ref_tab = next(g for g in s.advanced_groups() if g.title == "Reference")
    assert o in ref_tab.options and o.default_text() == "11"
    assert s.to_args({"genetic_code": 4}) == []                  # breseqy's own setting, not a breseq flag
    assert o.check(4) is None and o.check(11) is None
    assert o.check(7) and o.check(34) and o.check("x")         # codes 7, 8, 17-20 don't exist


def test_setting_fills_genes_without_a_tag(tmp_path):
    """Tag wins; the chosen code is used only for genes (and inserted DNA) that name no code."""
    from breseqy.report.reference import load_reference
    gff = tmp_path / "reference.gff3"
    gff.write_text("##gff-version 3\n##sequence-region\tchr\t1\t300\n"
                   "chr\t.\tCDS\t101\t136\t.\t+\t0\tID=A;Alias=A\n"
                   "chr\t.\tCDS\t101\t136\t.\t-\t0\tID=B;Alias=B;transl_table=11\n"
                   f"##FASTA\n>chr\n{SEQ}\n")
    gbk = _gbk(tmp_path, ("101..136", '/locus_tag="A"'),
               ("complement(101..136)", '/locus_tag="B"', "/transl_table=11"))
    for path in (gff, gbk):
        ref = load_reference(path, default_table=4)
        tables = {f.locus_tag: f.transl_table for f in ref.features["chr"]}
        assert tables == {"A": 4, "B": 11}, path.name
        assert ref.protein(next(f for f in ref.features["chr"] if f.locus_tag == "A")) == "MKKKWGGSLLL"
        assert ref.genetic_code("chr") == 4
        assert load_reference(path).genetic_code("chr") == 11   # default


def test_breseqy_copy_gets_the_code(tmp_path):
    from Bio import SeqIO
    from breseqy.engine.genbank_check import check_reference
    gbk = _gbk(tmp_path, ("101..136", '/locus_tag="A"', '/product="no code given"'),
               ("complement(200..235)", '/locus_tag="B"', "/transl_table=11"))
    assert check_reference(gbk, set()).ok                        # 11: nothing to add, breseq uses 11 anyway
    check = check_reference(gbk, set(), genetic_code=4)
    assert [p.kind for p in check.problems] == ["genetic_code"]
    assert "1 CDS doesn’t name a genetic code" in check.problems[0].message
    out = check.write_fixed()
    assert out.name == "ref_breseqy.gbk" and gbk.read_text().count("transl_table") == 1   # original untouched
    rec = SeqIO.read(out, "genbank")
    cds = {f.qualifiers["locus_tag"][0]: f.qualifiers for f in rec.features if f.type == "CDS"}
    assert cds["A"]["transl_table"] == ["4"] and cds["A"]["product"] == ["no code given"]
    assert cds["B"]["transl_table"] == ["11"]                    # its own tag is kept
    assert check_reference(out, set(), genetic_code=4).ok        # the copy now passes


def test_run_record_sets_the_code(tmp_path):
    import json
    from breseqy.report.reference import run_genetic_code
    assert run_genetic_code(tmp_path) is None                    # breseq wasn't run by breseqy
    rec = tmp_path / "breseqy_run.json"
    rec.write_text(json.dumps({"config": {"references": [], "options": {}}, "argv": []}))
    assert run_genetic_code(tmp_path) == 11                      # breseqy run, code left at 11
    rec.write_text(json.dumps({"config": {"references": [], "options": {"genetic_code": 4}}, "argv": []}))
    assert run_genetic_code(tmp_path) == 4
