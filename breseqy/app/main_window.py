"""breseqy main window (milestone 1: single run with live log)."""
from __future__ import annotations

import os
import re
import threading
from pathlib import Path

from PySide6.QtCore import QObject, Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices, QFont, QFontDatabase
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QFormLayout, QGroupBox, QHBoxLayout, QLabel,
    QLineEdit, QMainWindow, QMessageBox, QPlainTextEdit, QProgressBar,
    QPushButton, QSpinBox, QSplitter, QVBoxLayout, QWidget,
)

from breseqy import __version__
from breseqy.app.widgets import FileList, FolderPicker
from breseqy.engine.locate import Engine, EngineNotFound, find_engine
from breseqy.engine.runner import BreseqRun, RunConfig

REF_FILTER = "Reference genomes (*.gbk *.gb *.gbff *.genbank *.gff *.gff3 *.fasta *.fa *.fna);;All files (*)"
READS_FILTER = "Sequencing reads (*.fastq *.fq *.fastq.gz *.fq.gz);;All files (*)"


class _VersionProbe(QObject):
    done = Signal(dict)

    def start(self, engine: Engine) -> None:
        threading.Thread(target=lambda: self.done.emit(engine.probe_versions()),
                         daemon=True).start()


class MainWindow(QMainWindow):
    def __init__(self, engine: Engine | None, engine_error: str = ""):
        super().__init__()
        self.engine = engine
        self.run: BreseqRun | None = None
        self.setWindowTitle("breseqy")
        self.resize(960, 760)

        # ---- inputs ----------------------------------------------------
        self.refs = FileList("Choose reference genome files", REF_FILTER,
                             "Drag your reference genome here (GenBank .gbk is best)")
        self.reads = FileList("Choose sequencing read files", READS_FILTER,
                              "Drag your FASTQ read files here (both R1 and R2 if paired)")
        self.reads.changed.connect(self._suggest_name)

        self.name = QLineEdit()
        self.name.setPlaceholderText("e.g. EHH_25 (used in report titles)")
        self.name.textEdited.connect(lambda _: setattr(self, "_name_touched", True))
        self.name.textChanged.connect(self._suggest_output)
        self._name_touched = False

        self.output = FolderPicker("Choose where to save results")
        self._output_touched = False
        self.output.edit.textEdited.connect(lambda _: setattr(self, "_output_touched", True))

        self.threads = QSpinBox()
        cores = os.cpu_count() or 2
        self.threads.setRange(1, cores)
        self.threads.setValue(max(1, cores - 1))
        self.threads.setSuffix(f"  of {cores} processors")

        self.poly = QCheckBox("My sample is a mixed population (predict polymorphisms, -p)")
        self.nanopore = QCheckBox("Reads are Oxford Nanopore (-x)")
        self.limit = QSpinBox()
        self.limit.setRange(0, 100000)
        self.limit.setSpecialValueText("Use all reads")
        self.limit.setSuffix("× coverage")
        self.limit.setToolTip("Only analyze enough reads for this coverage (-l). Handy for quick test runs.")

        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.ExpandingFieldsGrow)
        form.addRow("Reference genome(s):", self.refs)
        form.addRow("Read files:", self.reads)
        form.addRow("Sample name:", self.name)
        form.addRow("Save results in:", self.output)
        form.addRow("Processors:", self.threads)
        form.addRow("Read limit:", self.limit)
        form.addRow("", self.poly)
        form.addRow("", self.nanopore)
        inputs = QGroupBox("New breseq run")
        inputs.setLayout(form)

        # ---- controls --------------------------------------------------
        self.run_btn = QPushButton("Run breseq")
        self.run_btn.setDefault(True)
        self.run_btn.clicked.connect(self._start)
        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self._cancel)
        self.open_btn = QPushButton("Open results")
        self.open_btn.setEnabled(False)
        self.open_btn.clicked.connect(self._open_results)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1)
        self.progress.setValue(0)
        self.progress.setTextVisible(False)
        self.stage = QLabel("Ready.")

        ctl = QHBoxLayout()
        ctl.addWidget(self.run_btn)
        ctl.addWidget(self.cancel_btn)
        ctl.addWidget(self.open_btn)
        ctl.addWidget(self.progress, 1)

        # ---- log -------------------------------------------------------
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(20000)
        mono = QFontDatabase.systemFont(QFontDatabase.FixedFont)
        mono.setPointSize(11)
        self.log.setFont(mono)

        top = QWidget()
        tl = QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.addWidget(inputs)
        tl.addLayout(ctl)
        tl.addWidget(self.stage)

        split = QSplitter(Qt.Vertical)
        split.addWidget(top)
        split.addWidget(self.log)
        split.setStretchFactor(1, 1)
        split.setCollapsible(0, False)

        central = QWidget()
        cl = QVBoxLayout(central)
        cl.addWidget(split)
        self.setCentralWidget(central)

        # ---- engine status ---------------------------------------------
        self.engine_label = QLabel()
        self.statusBar().addPermanentWidget(self.engine_label)
        if engine is None:
            self.engine_label.setText("breseq engine: missing")
            self.run_btn.setEnabled(False)
            self._append(engine_error)
        else:
            self.engine_label.setText("Checking breseq engine…")
            self._probe = _VersionProbe()
            self._probe.done.connect(self._show_versions)
            self._probe.start(engine)

    # ---- helpers -------------------------------------------------------
    def _append(self, line: str) -> None:
        self.log.appendPlainText(line)

    def _show_versions(self, v: dict) -> None:
        self.engine_label.setText(
            f"breseqy {__version__} · breseq {v.get('breseq')} · "
            f"bowtie2 {v.get('bowtie2')} · R {v.get('R')}"
        )

    def _suggest_name(self) -> None:
        if self._name_touched or not self.reads.paths():
            return
        stem = Path(self.reads.paths()[0]).name
        stem = re.sub(r"\.(fastq|fq)(\.gz)?$", "", stem, flags=re.I)
        stem = re.sub(r"(_S\d+)?(_L\d{3})?_R?[12](_001)?$", "", stem)
        self.name.setText(stem)

    def _suggest_output(self, name: str) -> None:
        if self._output_touched or not name or not self.reads.paths():
            return
        base = Path(self.reads.paths()[0]).parent
        self.output.set_path(str(base / f"breseq_{name}"))

    def _config(self) -> RunConfig:
        return RunConfig(
            references=self.refs.paths(),
            reads=self.reads.paths(),
            output_dir=self.output.path(),
            name=self.name.text().strip(),
            threads=self.threads.value(),
            polymorphism=self.poly.isChecked(),
            nanopore=self.nanopore.isChecked(),
            limit_fold_coverage=self.limit.value(),
        )

    def _set_running(self, running: bool) -> None:
        for w in (self.refs, self.reads, self.name, self.output, self.threads,
                  self.poly, self.nanopore, self.limit, self.run_btn):
            w.setEnabled(not running)
        self.cancel_btn.setEnabled(running)

    # ---- actions -------------------------------------------------------
    def _start(self) -> None:
        cfg = self._config()
        problems = cfg.validate()
        if problems:
            QMessageBox.warning(self, "Can't start yet", "\n\n".join(problems))
            return
        out = Path(cfg.output_dir)
        if (out / "output" / "index.html").exists():
            ans = QMessageBox.question(
                self, "Results already exist",
                f"{out} already contains breseq results.\n\n"
                "breseq will reuse finished steps from that run. To start fresh, "
                "choose a different folder.\n\nContinue in this folder?")
            if ans != QMessageBox.Yes:
                return
        self.log.clear()
        self.open_btn.setEnabled(False)
        self.progress.setRange(0, 0)  # busy until first stage
        self.stage.setText("Starting breseq…")
        self.run = BreseqRun(self.engine, cfg, self)
        self.run.output.connect(self._append)
        self.run.stage_changed.connect(self._on_stage)
        self.run.finished.connect(self._on_finished)
        self._set_running(True)
        self.run.start()

    def _cancel(self) -> None:
        if self.run and self.run.is_running():
            self.cancel_btn.setEnabled(False)
            self.stage.setText("Stopping…")
            self.run.cancel()

    def _on_stage(self, name: str, idx: int, total: int) -> None:
        self.progress.setRange(0, total)
        self.progress.setValue(idx - 1)
        self.stage.setText(f"Step {idx} of {total}: {name}")

    def _on_finished(self, code: int, status: str) -> None:
        self._set_running(False)
        self.progress.setRange(0, 1)
        self.progress.setValue(1 if status == "ok" else 0)
        has_results = (Path(self.run.config.output_dir) / "output" / "index.html").exists()
        self.open_btn.setEnabled(has_results)
        if status == "ok":
            self.stage.setText("Finished! Click “Open results” to see the mutations.")
        elif status == "cancelled":
            self.stage.setText("Cancelled. Running again in the same folder resumes where it stopped.")
        else:
            self.stage.setText(f"breseq stopped with an error (code {code}). See the log below.")

    def _open_results(self) -> None:
        if self.run:
            index = Path(self.run.config.output_dir) / "output" / "index.html"
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(index)))

    def closeEvent(self, e) -> None:
        if self.run and self.run.is_running():
            ans = QMessageBox.question(self, "breseq is still running",
                                       "Stop breseq and quit?")
            if ans != QMessageBox.Yes:
                e.ignore()
                return
            self.run.cancel()
            self.run.proc.waitForFinished(8000)
        e.accept()


def run_app(argv: list[str]) -> int:
    app = QApplication(argv)
    app.setApplicationName("breseqy")
    app.setApplicationVersion(__version__)
    try:
        engine, err = find_engine(), ""
    except EngineNotFound as exc:
        engine, err = None, str(exc)
    win = MainWindow(engine, err)
    win.show()
    return app.exec()
