"""Heme-binding motifs and multiheme domains (hemehunter rules)."""
from breseqy.report import draw
from breseqy.report.effects import GeneHit, ProteinChange
from breseqy.report.hemes import cluster, find_hemes, heme_effect
from breseqy.report.reference import Feature

# OmcZ (GSU2076) from the lab's GSU GenBank: 7 CXXCH + 1 CX14CH = 8 hemes
OMCZ = (
        "MKKKVLIGASLAAVVLTGAAMVGAAVPPPPVNQFLGIYDTKFPNLTKADCLECHVSDTVLVQQHHALINTVTPPASCINTSGTVPPTLATGCHVMVPDGS"
        "GGFTFQDFRNCFNCHTQTPHHTSPAAVAKDCKYCHGNFIDNPLDGHYIPTYSASSVTPMPSGRSVTATDGNVVIVQGCEACHQAAPNAIDPKTNTVRPIF"
        "SNQDTHHGTGITDCNLCHNTSSNVPIRQCEVCHGVNSLHNIQKDSPNAANLGTVKPGLEDLGWGHIGNNWDCQGCHWSWFGNSSPYTNATVPAINGQSSY"
        "TVTAGKEAVLTIVGSSFVNVGPDGVTTYQPTVALVSGSTSLTLTPFSVTESEIKVSVPALVEGVYELRITKANKVSNLAKLTVAPARIIASATLATGKTL"
        "TITGTGFGPAPSSEYDAGIGVYAGTTQANVISWSDTKVVATSPDFATNGYVTVKTINGPLSGKILAAPKKVKR")


def _motif_protein(spacer_x="AA", n=3, gap="G" * 20):
    return "M" + gap + gap.join(f"C{spacer_x}CH" for _ in range(n)) + gap


def test_canonical_only_below_three():
    p = "M" + "G" * 10 + "CAACH" + "G" * 10 + "CAAACH" + "G" * 10 + "CAACH" + "G" * 10
    s = find_hemes(p)
    assert [m.kind for m in s.motifs] == ["CXXCH", "CXXCH"]      # CXXXCH ignored: only 2 CXXCH
    assert not s.multiheme


def test_noncanonical_after_three_canonical():
    p = _motif_protein() + "CAAACH" + "G" * 20 + "CACH" + "G" * 20 + "C" + "A" * 15 + "CH"
    s = find_hemes(p)
    assert [m.kind for m in s.motifs] == ["CXXCH"] * 3 + ["CXXXCH", "CXCH", "CX15CH"]
    assert s.multiheme and len(s.clusters) == 1


def test_no_residue_used_twice():
    # CAACH CH... : the CH of the CXXCH can't be reused by a long-spaced motif starting earlier,
    # and the first C of a motif can't start a second one
    p = _motif_protein() + "CAACHAAAACH"
    s = find_hemes(p)
    used = [i for m in s.motifs for i in (m.start, m.end - 1, m.end)]
    assert len(used) == len(set(used))
    assert sum(m.canonical for m in s.motifs) == 4


def test_short_spacers_exclude_c_and_h():
    p = _motif_protein() + "CAHACH" + "G" * 20 + "CHCH"
    kinds = [m.kind for m in find_hemes(p).motifs]
    assert "CXXXCH" not in kinds and "CXCH" not in kinds


def test_omcz_matches_hemehunter():
    s = find_hemes(OMCZ)
    assert len(s.motifs) == 8 and s.n_canonical == 7
    assert [m.kind for m in s.motifs if not m.canonical] == ["CX14CH"]
    assert len(s.clusters) == 1 and s.clusters[0].multiheme


def test_clusters_split_at_long_gaps():
    p = _motif_protein() + "G" * 120 + "CAACH" + "G" * 10 + "CAACH" + "G" * 10 + "CAACH"
    s = find_hemes(p)
    assert [len(c.motifs) for c in s.clusters] == [3, 3]
    assert cluster(s.motifs, gap=200)[0].motifs == s.motifs


def test_sentences():
    p = _motif_protein()                  # motifs at 22-26, 47-51, 72-76
    s = find_hemes(p)
    assert "cysteines that attach the heme in heme motif 2 of 3 (CAACH, residues 47–51)" in \
        heme_effect(ProteinChange("missense", 97, aa_start=47, aa_end=47), s)
    assert "histidine" in heme_effect(ProteinChange("missense", 97, aa_start=51, aa_end=51), s)
    assert "not on its cysteines" in heme_effect(ProteinChange("missense", 97, aa_start=48, aa_end=48), s)
    assert heme_effect(ProteinChange("missense", 97, aa_start=30, aa_end=30), s) == ""
    assert "keeps 1 and loses 2 of its 3 heme-binding motifs" in \
        heme_effect(ProteinChange("nonsense", 97, new_len=40, aa_start=41), s)
    assert "loses all 3" in heme_effect(ProteinChange("frameshift", 97, aa_start=10), s)
    assert "multiheme cytochrome" in heme_effect(ProteinChange("deleted", 97, new_len=0), s)
    assert "heme motifs 2–3 of 3" in heme_effect(ProteinChange("inframe_deletion", 97, aa_start=45, aa_end=75), s)
    assert heme_effect(ProteinChange("synonymous", 97, aa_start=47, aa_end=47), s) == ""


def test_heme_row_drawn():
    p = _motif_protein()
    f = Feature("chr", "CDS", 1, 3 * len(p) + 3, 1, locus_tag="X_1", name="cytX", translation=p)
    h = GeneHit(f, "coding", protein=ProteinChange("missense", len(p), aa_start=47, aa_end=47, label="C47Y"))
    h.hemes = find_hemes(p)
    svg = draw.Svg()
    draw.draw_protein(svg, h, None, 0)
    out = svg.render()
    assert "multiheme cytochrome domain: 3 heme-binding motifs" in out
    assert out.count("heme motif ") == 3 and "Heme motifs found by breseqy" in out


def test_inframe_deletion_of_every_motif():
    s = find_hemes(_motif_protein())
    assert heme_effect(ProteinChange("inframe_deletion", 97, aa_start=10, aa_end=90), s) == \
        "The deleted residues remove or break all 3 heme-binding motifs."
