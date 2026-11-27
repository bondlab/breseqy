"""Big runs: only the most important figures are drawn in advance (A3)."""
from types import SimpleNamespace

from breseqy.report import report as R

CDS = "ATG" + "AAA" * 10 + "GGC" * 10 + "CTG" * 8 + "TAA"   # 90 bp gene at 101..190
SEQ = "C" * 100 + CDS + "T" * 110


def _ev(key, freq, tier=None):
    extra = {} if tier is None else {"tier": tier}
    return SimpleNamespace(key=key, frequency=freq, extra=extra)


def test_choose_figures_order_and_cap():
    evs = [_ev("low_silent", 0.10, 3), _ev("low_protein", 0.10, 1), _ev("high_silent", 0.80, 3),
           _ev("high_protein", 0.80, 1), _ev("junction", 0.50), _ev("low_promoter", 0.05, 2),
           _ev("seq_error", 1.0, 4)]
    got = [e.key for e in R.choose_figures(evs, 0.30)]
    # above the cutoff first (by tier, junctions with tier 2), then rarer protein/promoter changes;
    # rare silent changes are only drawn on request
    assert got == ["high_protein", "junction", "high_silent", "seq_error", "low_protein", "low_promoter"]
    assert [e.key for e in R.choose_figures(evs, 0.30, limit=2)] == ["high_protein", "junction"]
    assert len(R.choose_figures(evs, 0.0)) == 7          # consensus-style: everything qualifies


def test_time_left():
    assert R._time_left(1.0, 2, 300) == ""               # too early to tell
    assert R._time_left(10.0, 10, 60) == ", about 50 s left"
    assert R._time_left(10.0, 10, 300) == ", about 5 min left"
    assert R._time_left(10.0, 10, 1000) == ", about 16 min left"
    assert R._time_left(10.0, 300, 300) == ""


def test_report_draws_only_the_cap(tmp_path, monkeypatch):
    run = tmp_path / "run"
    (run / "data").mkdir(parents=True)
    (run / "output").mkdir()
    (run / "data" / "reference.gff3").write_text(
        "##gff-version 3\n##sequence-region\tchr\t1\t300\n"
        "chr\t.\tCDS\t101\t190\t.\t+\t0\tAlias=A_1;ID=A_1;Name=geneA;Note=test protein\n"
        f"##FASTA\n>chr\n{SEQ}\n")
    snps = [(104, "T", 0.9), (134, "C", 0.6), (137, "G", 0.08), (60, "A", 0.07), (250, "A", 0.05), (20, "G", 0.5)]
    (run / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\n" + "".join(
        f"SNP\t{i}\t.\tchr\t{p}\t{b}\tfrequency={f}\n" for i, (p, b, f) in enumerate(snps, 1)))
    monkeypatch.setattr(R, "MAX_FIGURES", 2)
    res = R.build_report(run, png=False, pdf=False, link_breseq_index=False, save_unmapped=False)
    html = res.html.read_text()
    figs = sorted(p.name for p in (res.html.parent / "figures").glob("*"))
    assert figs == [f"SNP_{i}.svg" for i in range(1, 7)]              # every event has a file
    cards = html.split('<section id="cards">')[1]
    assert cards.count('<div class="paper"><svg') == 2                 # two drawn in advance
    assert html.count('<button type="button" class="draw"') == 4      # the rest on request
    assert html.count('class="drawlink"') == 4
    assert any("Figures for the 2 most important of the 6 changes" in n for n in res.notes)
