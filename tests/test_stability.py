"""Crash resistance: figures drawn on the main thread, reports that survive a failed PNG/PDF export,
crash markers, and opening files with macOS's own `open`."""
import os
import threading

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtCore import QEventLoop, QTimer
from PySide6.QtWidgets import QApplication

from breseqy.report import export

SVG = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 50" width="100" height="50">'
       '<text x="5" y="30">test</text></svg>')


@pytest.fixture(scope="module")
def app():
    a = QApplication.instance() or QApplication([])
    export.install_main_thread_drawing()
    yield a
    export._runner = None


def test_background_drawing_runs_on_main_thread(app, tmp_path, monkeypatch):
    where = []
    real = export._svg_to_png
    monkeypatch.setattr(export, "_svg_to_png", lambda *a: (where.append(threading.current_thread()), real(*a)))
    out, err = tmp_path / "a.png", []
    loop = QEventLoop()

    def worker():
        try:
            export.svg_to_png(SVG, str(out))        # called from a background thread, as the report does
        except Exception as exc:
            err.append(exc)

    t = threading.Thread(target=worker)
    t.start()
    poll = QTimer()                         # the main thread keeps its event loop running while it waits
    poll.timeout.connect(lambda: t.is_alive() or loop.quit())
    poll.start(20)
    QTimer.singleShot(10_000, loop.quit)
    loop.exec()
    poll.stop()
    t.join(5)
    assert not err and out.exists()
    assert where == [threading.main_thread()]


def test_errors_come_back_to_the_calling_thread(app, monkeypatch):
    def boom(*a):
        raise OSError("disk full")
    monkeypatch.setattr(export, "_svg_to_png", boom)
    with pytest.raises(OSError, match="disk full"):
        export.svg_to_png(SVG, "/nowhere.png")            # same thread: called directly


def _tiny_run(tmp_path):
    from breseqy.troubleshoot import _tiny_run as make
    return make(tmp_path)


def test_report_survives_failed_png_and_pdf(tmp_path, monkeypatch):
    from breseqy.report import report as R
    run = tmp_path / "run"
    (run / "data").mkdir(parents=True)
    (run / "output").mkdir()
    cds = "ATG" + "AAA" * 10 + "GGC" * 10 + "CTG" * 8 + "TAA"
    (run / "data" / "reference.gff3").write_text(
        "##gff-version 3\n##sequence-region\tchr\t1\t300\n"
        "chr\t.\tCDS\t101\t190\t.\t+\t0\tAlias=A_1;ID=A_1;Name=geneA;Note=test protein\n"
        f"##FASTA\n>chr\n{'C' * 100 + cds + 'T' * 110}\n")
    (run / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\nSNP\t1\t.\tchr\t104\tT\nSNP\t2\t.\tchr\t134\tC\n")

    def fail(*a, **k):
        raise RuntimeError("QPainter refused")
    monkeypatch.setattr(export, "svg_to_png", fail)
    monkeypatch.setattr(export, "svgs_to_pdf", fail)
    res = R.build_report(run, link_breseq_index=False, save_unmapped=False)
    assert res.html.exists() and res.pdf is None
    assert any("PNG copies of the figures couldn't be made" in n for n in res.notes)
    assert any("PDF of figures couldn't be made" in n for n in res.notes)
    html = res.html.read_text()
    assert ".png" not in html.split('<section id="cards">')[1]            # no links to PNGs that don't exist
    assert len(list((res.html.parent / "figures").glob("*.svg"))) == 2


def test_crash_markers(tmp_path, monkeypatch):
    from breseqy.app import report_worker as W
    monkeypatch.setattr(W, "marker_dir", lambda: tmp_path / "markers")
    assert W.crashed_reports() == []
    (tmp_path / "markers").mkdir()
    (tmp_path / "markers" / "abc.txt").write_text("/runs/S1")
    assert W.crashed_reports() == ["/runs/S1"]
    assert W.crashed_reports() == []                     # cleared once reported


def test_marker_removed_when_report_thread_ends(app, tmp_path, monkeypatch):
    from breseqy.app import report_worker as W
    monkeypatch.setattr(W, "marker_dir", lambda: tmp_path / "markers")
    loop, got = QEventLoop(), []
    th = W.start_report(None, str(tmp_path / "missing_run"), None, lambda *a: None,
                        lambda r: (got.append("done"), loop.quit()), lambda m: (got.append("failed"), loop.quit()))
    assert len(list((tmp_path / "markers").glob("*.txt"))) == 1          # written while the report is made
    QTimer.singleShot(10_000, loop.quit)
    loop.exec()
    th.wait(5000)
    app.processEvents()
    assert got == ["failed"] and not list((tmp_path / "markers").glob("*.txt"))


def test_open_path_uses_macos_open(monkeypatch):
    import subprocess
    import sys
    from breseqy.app import widgets
    calls = []
    monkeypatch.setattr(sys, "platform", "darwin")
    monkeypatch.setattr(subprocess, "Popen", lambda args, **k: calls.append(args))
    assert widgets.open_path("/tmp/report.html")
    assert calls == [["/usr/bin/open", "/tmp/report.html"]]
