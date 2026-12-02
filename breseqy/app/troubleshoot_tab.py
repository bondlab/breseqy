"""Troubleshooting tab: one button per part of breseqy, each result written to a log on the Desktop."""
from __future__ import annotations

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QGridLayout, QHBoxLayout, QLabel, QPushButton, QScrollArea, QVBoxLayout, QWidget,
)

from breseqy.app.report_worker import run_in_thread
from breseqy.app.widgets import StatusDot, help_style
from breseqy import troubleshoot as T

# (key, button text, what it checks, function returning a Result)
TESTS = [
    ("system", "System details", "macOS version, chip, Rosetta, memory, free space, where the app runs from",
     T.system_info),
    ("write", "Folder access", "breseqy can write to your home, Desktop, Documents, temporary and results folders",
     lambda: None),
    ("imports", "Python parts", "the Python libraries inside breseqy load (Biopython, numpy, Qt…)",
     lambda: T.run_child("imports", 60)),
    ("engine", "breseq engine", "the built-in breseq, bowtie2 and R are present and report their versions",
     T.engine_check),
    ("breseq", "breseq", "breseq starts", T.breseq_version),
    ("bowtie2", "bowtie2", "bowtie2 can build an index of a small genome", T.bowtie2_index),
    ("r", "R", "R starts and calculates", T.r_basic),
    ("r_plot", "R plotting", "R can draw PNG and PDF plots (breseq uses these for coverage plots)", T.r_plot),
    ("draw_main", "Drawing pictures", "Qt can draw a figure to PNG", lambda: T.run_child("draw_main", 120)),
    ("draw_thread", "Drawing in the background", "Qt can draw a figure on a background thread, as the report does",
     lambda: T.run_child("draw_thread", 120)),
    ("pdf_main", "Writing a PDF", "Qt can write a PDF of figures", lambda: T.run_child("pdf_main", 120)),
    ("pdf_thread", "PDF in the background", "Qt can write the PDF on a background thread, as the report does",
     lambda: T.run_child("pdf_thread", 120)),
    ("report", "Building a report", "a full breseqy report from a tiny made-up run (no breseq needed)",
     lambda: T.run_child("report", 300)),
    ("browser_open", "Open browser (macOS)", "macOS's own command opens a test page in your web browser",
     T.browser_open_command),
    ("browser_qt", "Open browser (as breseqy does)", "the exact call breseqy uses to show a report",
     lambda: T.run_child("browser_qt", 60)),
    ("interpro", "Protein domain website", "InterPro can be reached (only if you use protein domains)",
     T.interpro_check),
    ("selftest", "Installation test", "a small real breseq run and report, in a separate process (about a minute)",
     lambda: T.run_child("selftest", 900)),
    ("crashes", "Earlier crash reports", "copies macOS crash reports and breseqy's crash traceback into the log",
     T.crash_reports),
]


class TroubleshootTab(QWidget):
    def __init__(self, main, parent=None):
        super().__init__(parent)
        self.main = main
        self.log = T.TroubleLog()
        self._started = False
        self._threads = []
        self._queue: list[str] = []
        self.rows = {}
        intro = QLabel("If breseqy crashes or something doesn't work, test each part here. Every result is saved "
                       f"to <b>{self.log.path.name}</b> on your Desktop — send that file to whoever helps you. "
                       "Tests that could crash run in a separate process, so breseqy stays open.")
        intro.setWordWrap(True)
        grid = QGridLayout()
        grid.setColumnStretch(3, 1)
        for i, (key, title, tip, fn) in enumerate(TESTS):
            btn = QPushButton(title)
            btn.setToolTip(tip)
            btn.clicked.connect(lambda _=False, k=key: self.run_test(k))
            dot = StatusDot()
            dot.set_state("off", "Not tested yet.")
            info = QLabel(tip)
            info.setWordWrap(True)
            info.setStyleSheet(help_style())
            grid.addWidget(btn, i, 0)
            grid.addWidget(dot, i, 1)
            grid.addWidget(info, i, 3)
            self.rows[key] = (btn, dot, info, fn)
        self.all_btn = QPushButton("Run All Tests")
        self.all_btn.setToolTip("Run every test in turn (the browser opens twice; the installation test takes "
                                "about a minute)")
        self.all_btn.clicked.connect(self.run_all)
        open_log = QPushButton("Open Log")
        open_log.clicked.connect(lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.log.path))))
        diag = QPushButton("Save Diagnostics…")
        diag.setToolTip("Also make the diagnostics zip of the last run (Help › Save Diagnostics)")
        diag.clicked.connect(self.main._save_diagnostics)
        top = QHBoxLayout()
        for w in (self.all_btn, open_log, diag):
            top.addWidget(w)
        top.addStretch()
        body = QWidget()
        v = QVBoxLayout(body)
        v.addWidget(intro)
        v.addLayout(top)
        v.addLayout(grid)
        v.addStretch()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(body)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addWidget(scroll)
        self.rows["write"] = (*self.rows["write"][:3], self._write_test)

    def _write_test(self):
        extra = [str(self.main.results_dir) if self.main.results_dir else "", self.main.output.path()]
        return T.write_access(extra)

    def showEvent(self, ev) -> None:
        if not self._started:                 # the log starts when someone opens this tab
            self._started = True
            self.log.section("breseqy troubleshooting opened")
            r = T.system_info()
            self.log.write(r.details)
            self._show("system", r)
        super().showEvent(ev)

    # -------------------------------------------------------------------- running
    def run_test(self, key: str) -> None:
        btn, dot, info, fn = self.rows[key]
        title = btn.text()
        self.log.section(f"TEST {title}")
        self.log.write(f"started: {btn.toolTip()}")    # on disk before the test, in case it takes breseqy down
        dot.set_state("checking", "Running…")
        info.setText("running…")
        btn.setEnabled(False)

        def done(r):
            btn.setEnabled(True)
            self._show(key, r)
            self.log.write(f"{'PASS' if r.ok else 'FAIL'}: {r.summary}")
            if r.details:
                self.log.write(r.details)
            self._next()

        def failed(tb):
            btn.setEnabled(True)
            r = T.Result(False, "the test itself hit an error", tb)
            self._show(key, r)
            self.log.write("FAIL (error in the test):\n" + tb)
            self._next()

        self._threads.append(run_in_thread(self, lambda p: fn(), done, failed))

    def run_all(self) -> None:
        self.log.section("RUN ALL TESTS")
        self.all_btn.setEnabled(False)
        self._queue = [k for k, *_ in TESTS]
        self._next()

    def _next(self) -> None:
        if self._queue:
            self.run_test(self._queue.pop(0))
        elif not self.all_btn.isEnabled():
            self.all_btn.setEnabled(True)
            self.log.write("all tests finished")
            self.main._append(f"Troubleshooting results saved to {self.log.path}")

    def _show(self, key: str, r) -> None:
        _, dot, info, _ = self.rows[key]
        dot.set_state("ok" if r.ok else "fail", r.summary)
        info.setText(r.summary)
        info.setToolTip(r.details[-1500:] if r.details else r.summary)
