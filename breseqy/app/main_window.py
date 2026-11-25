"""breseqy main window: configure and run one breseq job."""
from __future__ import annotations

import json
import os
import re
import shlex
import threading
from pathlib import Path

from PySide6.QtCore import QObject, QSettings, Qt, QUrl, Signal
from PySide6.QtGui import QAction, QDesktopServices, QFontDatabase, QKeySequence
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QFileDialog, QFormLayout, QGroupBox, QHBoxLayout,
    QLabel, QLineEdit, QMainWindow, QMessageBox, QPlainTextEdit, QProgressBar,
    QPushButton, QScrollArea, QSpinBox, QSplitter, QTabWidget, QToolButton, QVBoxLayout,
    QWidget,
)

from breseqy import __version__
from breseqy.app.options_form import build_forms
from breseqy.app.widgets import FileList, FolderPicker
from breseqy.engine.inputs import INFO, preflight
from breseqy.engine.locate import Engine, EngineNeedsSetup, EngineNotFound, find_engine, install_engine
from breseqy.engine.runner import BreseqRun, RunConfig
from breseqy.engine.schema import load_schema
from breseqy.app.preferences import PreferencesDialog, ask_interpro_once, load_interpro
from breseqy.app.report_worker import run_in_thread, start_report
from breseqy.app.compare_tab import CompareTab
from breseqy.app.queue_tab import QueueTab
from breseqy.report.reference import find_run_reference

REF_FILTER = "Reference genomes (*.gbk *.gb *.gbff *.genbank *.gff *.gff3 *.fasta *.fa *.fna);;All files (*)"
READS_FILTER = "Sequencing reads (*.fastq *.fq *.fastq.gz *.fq.gz *.sam);;All files (*)"
SETTINGS_FILTER = "breseqy settings (*.breseqy.json *.json)"
DOCS_URL = "https://github.com/barricklab/breseq/wiki"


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
        self.results_dir: Path | None = None
        self.report_html: Path | None = None
        self._report_thread = None
        self.schema = load_schema()
        # BRESEQY_SETTINGS lets test scripts use their own preferences, never the user's
        self.prefs = QSettings("breseqy", os.environ.get("BRESEQY_SETTINGS", "breseqy"))
        self.setWindowTitle("breseqy")
        self.resize(1000, 860)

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

        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.ExpandingFieldsGrow)
        form.addRow("Reference genome(s):", self.refs)
        form.addRow("Read files:", self.reads)
        form.addRow("Sample name:", self.name)
        form.addRow("Save results in:", self.output)
        form.addRow("Processors:", self.threads)
        inputs = QGroupBox("Files")
        inputs.setLayout(form)

        # ---- options from schema --------------------------------------
        self.basic, self.advanced = build_forms(self.schema)
        basic_box = QGroupBox("Options")
        bl = QVBoxLayout(basic_box)
        bl.setContentsMargins(4, 4, 4, 4)
        bl.addWidget(self.basic)
        self.basic.fields["polymorphism"].changed.connect(self._mode_changed)

        self.adv_toggle = QToolButton()
        self.adv_toggle.setCheckable(True)
        self.adv_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.adv_toggle.setArrowType(Qt.RightArrow)
        self.adv_toggle.setStyleSheet("QToolButton { border: none; font-weight: 600; }")
        self.adv_toggle.toggled.connect(self._toggle_advanced)
        self.adv_reset = QPushButton("Reset advanced to defaults")
        self.adv_reset.clicked.connect(lambda: self.advanced.set_values({}))
        adv_head = QHBoxLayout()
        adv_head.addWidget(self.adv_toggle)
        adv_head.addStretch()
        adv_head.addWidget(self.adv_reset)
        self.advanced.setMinimumHeight(300)
        self.advanced.setVisible(False)
        self.adv_reset.setVisible(False)

        for w in (self.refs, self.reads, self.output, self.basic, self.advanced):
            w.changed.connect(self._update_command)
        for sig in (self.name.textChanged, self.threads.valueChanged):
            sig.connect(self._update_command)

        self.command = QPlainTextEdit()
        self.command.setReadOnly(True)
        mono = QFontDatabase.systemFont(QFontDatabase.FixedFont)
        mono.setPointSize(10)
        self.command.setFont(mono)
        self.command.setFixedHeight(64)
        self.command.setToolTip("The exact breseq command that will run. You can copy it.")

        form_widget = QWidget()
        fl = QVBoxLayout(form_widget)
        fl.addWidget(inputs)
        fl.addWidget(basic_box)
        fl.addLayout(adv_head)
        fl.addWidget(self.advanced)
        fl.addWidget(QLabel("Command:"))
        fl.addWidget(self.command)
        fl.addStretch()
        form_scroll = QScrollArea()
        form_scroll.setWidgetResizable(True)
        form_scroll.setWidget(form_widget)
        form_scroll.setFrameShape(QScrollArea.NoFrame)

        # ---- controls --------------------------------------------------
        self.run_btn = QPushButton("Run breseq")
        self.run_btn.setDefault(True)
        self.run_btn.clicked.connect(self._start)
        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self._cancel)
        self.open_btn = QPushButton("Open report")
        self.open_btn.setEnabled(False)
        self.open_btn.setToolTip("Open the breseqy report with gene and protein drawings")
        self.open_btn.clicked.connect(self._open_results)
        self.breseq_btn = QPushButton("breseq page")
        self.breseq_btn.setEnabled(False)
        self.breseq_btn.setToolTip("Open breseq's own results page (index.html)")
        self.breseq_btn.clicked.connect(self._open_breseq_page)
        self.auto_open = QCheckBox("Open results when finished")
        self.auto_open.setChecked(self.prefs.value("open_when_done", True, type=bool))
        self.auto_open.toggled.connect(lambda v: self.prefs.setValue("open_when_done", v))
        self.progress = QProgressBar()
        self.progress.setRange(0, 1)
        self.progress.setValue(0)
        self.progress.setTextVisible(False)
        self.stage = QLabel("Ready.")

        ctl = QHBoxLayout()
        ctl.addWidget(self.run_btn)
        self.queue_btn = QPushButton("Add to queue")
        self.queue_btn.setToolTip("Run later, after the samples already in the queue")
        self.queue_btn.clicked.connect(lambda: (self.queue_tab._add_current(), self.tabs.setCurrentWidget(self.queue_tab)))
        ctl.addWidget(self.queue_btn)
        ctl.addWidget(self.cancel_btn)
        ctl.addWidget(self.open_btn)
        ctl.addWidget(self.breseq_btn)
        ctl.addWidget(self.progress, 1)
        ctl.addWidget(self.auto_open)

        # ---- log -------------------------------------------------------
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(20000)
        logfont = QFontDatabase.systemFont(QFontDatabase.FixedFont)
        logfont.setPointSize(11)
        self.log.setFont(logfont)

        bottom = QWidget()
        bl2 = QVBoxLayout(bottom)
        bl2.setContentsMargins(0, 0, 0, 0)
        bl2.addLayout(ctl)
        bl2.addWidget(self.stage)
        bl2.addWidget(self.log, 1)

        split = QSplitter(Qt.Vertical)
        self.tabs = QTabWidget()
        self.tabs.addTab(form_scroll, "New run")
        self.queue_tab = QueueTab(self)
        self.compare_tab = CompareTab(self)
        self.tabs.addTab(self.queue_tab, "Queue")
        self.tabs.addTab(self.compare_tab, "Compare")
        split.addWidget(self.tabs)
        split.addWidget(bottom)
        split.setStretchFactor(0, 4)
        split.setStretchFactor(1, 1)
        split.setSizes([640, 180])
        split.setCollapsible(0, False)

        central = QWidget()
        cl = QVBoxLayout(central)
        cl.addWidget(split)
        self.setCentralWidget(central)
        self._build_menus()

        # ---- engine status ---------------------------------------------
        self.engine_label = QLabel()
        self.statusBar().addPermanentWidget(self.engine_label)
        if engine is None:
            self.engine_label.setText("breseq engine: missing")
            self.run_btn.setEnabled(False)
            if engine_error:
                self._append(engine_error)
        else:
            self.set_engine(engine)

        self._restore_last_options()
        self._toggle_advanced(False)
        self._update_command()

    def set_engine(self, engine: Engine) -> None:
        self.engine = engine
        self.run_btn.setEnabled(True)
        self.engine_label.setText("Checking breseq engine…")
        self._probe = _VersionProbe()
        self._probe.done.connect(self._show_versions)
        self._probe.start(engine)
        self._update_command()

    def setup_engine(self, need: EngineNeedsSetup) -> None:
        """First launch: unpack the bundled engine with a progress bar."""
        self.run_btn.setEnabled(False)
        self.menuBar().setEnabled(False)
        self.engine_label.setText("Setting up breseq…")
        self.stage.setText("First launch: setting up breseq, bowtie2 and R (one time, under a minute)…")
        self.progress.setRange(0, 0)

        def prog(msg, i, n):
            if n:
                self.progress.setRange(0, n)
                self.progress.setValue(i)
            else:
                self.progress.setRange(0, 0)
            self.stage.setText(f"First launch: {msg}…")

        def done(engine):
            self.menuBar().setEnabled(True)
            self.progress.setRange(0, 1)
            self.progress.setValue(0)
            self.stage.setText("breseq is set up. Ready.")
            self._append(f"breseq engine installed in {engine.root}")
            self.set_engine(engine)

        def failed(tb):
            self.menuBar().setEnabled(True)
            self.progress.setRange(0, 1)
            self.stage.setText("breseq could not be set up. See the log below.")
            self._append(tb)
            QMessageBox.critical(self, "Setup failed",
                                 "breseqy couldn't set up its built-in copy of breseq.\n\n"
                                 + tb.strip().splitlines()[-1])

        self._setup_thread = run_in_thread(
            self, lambda p: install_engine(need.archive, need.target, p), done, failed, prog)

    def _selftest(self) -> None:
        if self.engine is None or (self.run and self.run.is_running()):
            QMessageBox.information(self, "Not now", "Wait until breseq is set up and not running.")
            return
        from breseqy.selftest import run_selftest
        self.run_btn.setEnabled(False)
        self.progress.setRange(0, 0)
        self._append("Testing the installation with a small made-up genome…")

        def done(res):
            self.run_btn.setEnabled(True)
            self.progress.setRange(0, 1)
            self.progress.setValue(1 if res.ok else 0)
            for m in res.messages:
                self._append("  " + m)
            verdict = "passed" if res.ok else "FAILED"
            self.stage.setText(f"Installation test {verdict} ({res.seconds:.0f} s).")
            box = QMessageBox.information if res.ok else QMessageBox.warning
            box(self, f"Installation test {verdict}",
                ("Everything works: breseq found the two planted mutations and the report was built."
                 if res.ok else "Something is wrong:\n\n" + "\n".join(res.messages)) +
                f"\n\nTest files: {res.out_dir}")
            if res.report_html:
                self.report_html = res.report_html
                self.results_dir = res.out_dir / "breseq"
                self.open_btn.setEnabled(True)
                self.breseq_btn.setEnabled(True)

        def failed(tb):
            self.run_btn.setEnabled(True)
            self.progress.setRange(0, 1)
            self._append(tb)
            self.stage.setText("Installation test crashed. See the log below.")

        self._test_thread = run_in_thread(
            self, lambda p: run_selftest(self.engine, progress=lambda m: p(m)), done, failed,
            lambda m: self.stage.setText(f"Installation test: {m}…"))

    # ---- menus ---------------------------------------------------------
    def _build_menus(self) -> None:
        m = self.menuBar().addMenu("&File")
        a = QAction("Open Settings…", self, shortcut=QKeySequence.Open)
        a.triggered.connect(self._load_settings_dialog)
        m.addAction(a)
        a = QAction("Save Settings As…", self, shortcut=QKeySequence.Save)
        a.triggered.connect(self._save_settings_dialog)
        m.addAction(a)
        m.addSeparator()
        a = QAction("Make Report for an Existing breseq Folder…", self, shortcut=QKeySequence("Ctrl+R"))
        a.triggered.connect(self._report_existing_dialog)
        m.addAction(a)
        m.addSeparator()
        a = QAction("Preferences…", self, shortcut=QKeySequence.Preferences)
        a.setMenuRole(QAction.PreferencesRole)
        a.triggered.connect(lambda: PreferencesDialog(self.prefs, self).exec())
        m.addAction(a)
        a = QAction("Reset All Options to Defaults", self)
        a.triggered.connect(self._reset_options)
        m.addAction(a)
        h = self.menuBar().addMenu("&Help")
        a = QAction("breseqy User Guide", self, shortcut=QKeySequence.HelpContents)
        a.triggered.connect(self._open_guide)
        h.addAction(a)
        a = QAction("breseq Documentation", self)
        a.triggered.connect(lambda: QDesktopServices.openUrl(QUrl(DOCS_URL)))
        h.addAction(a)
        a = QAction("Test breseqy Installation…", self)
        a.triggered.connect(self._selftest)
        h.addAction(a)
        a = QAction("Licenses", self)
        a.triggered.connect(self._open_licenses)
        h.addAction(a)
        a = QAction("About breseqy", self)
        a.triggered.connect(self._about)
        h.addAction(a)

    # ---- helpers -------------------------------------------------------
    def _append(self, line: str) -> None:
        self.log.appendPlainText(line)

    def _show_versions(self, v: dict) -> None:
        self.engine_label.setText(
            f"breseqy {__version__} · breseq {v.get('breseq')} · "
            f"bowtie2 {v.get('bowtie2')} · R {v.get('R')}"
        )
        self._update_command()

    def _suggest_name(self) -> None:
        if self._name_touched or not self.reads.paths():
            return
        stem = Path(self.reads.paths()[0]).name
        stem = re.sub(r"\.(fastq|fq)(\.gz)?$", "", stem, flags=re.I)
        stem = re.sub(r"(_S\d+)?(_L\d{3})?[._]R?[12](_001)?$", "", stem)
        self.name.setText(stem)

    def _suggest_output(self, name: str) -> None:
        if self._output_touched or not name or not self.reads.paths():
            return
        base = Path(self.reads.paths()[0]).parent
        self.output.set_path(str(base / f"breseq_{name}"))

    def _mode_changed(self) -> None:
        poly = self.basic.fields["polymorphism"].is_set()
        self.advanced.set_mode(poly)

    def _toggle_advanced(self, on: bool) -> None:
        self.advanced.setVisible(on)
        self.adv_reset.setVisible(on)
        self.adv_toggle.setArrowType(Qt.DownArrow if on else Qt.RightArrow)
        self._update_adv_title()

    def _update_adv_title(self) -> None:
        n = self.advanced.changed_count()
        self.adv_toggle.setText("Advanced options" + (f"  ({n} changed)" if n else ""))

    def _options(self) -> dict:
        return {**self.basic.values(), **self.advanced.values()}

    def _config(self) -> RunConfig:
        return RunConfig(
            references=self.refs.paths(),
            reads=self.reads.paths(),
            output_dir=self.output.path(),
            name=self.name.text().strip(),
            threads=self.threads.value(),
            options=self._options(),
        )

    def _update_command(self) -> None:
        self._update_adv_title()
        if self.engine is None:
            return
        try:
            argv = self._config().argv(self.engine)
        except Exception as exc:  # never let the preview break the form
            self.command.setPlainText(f"(can't build command: {exc})")
            return
        argv[0] = "breseq"
        self.command.setPlainText(" ".join(shlex.quote(a) for a in argv))

    def interpro_settings(self):
        return load_interpro(self.prefs)

    def _set_running(self, running: bool) -> None:
        for w in (self.refs, self.reads, self.name, self.output, self.threads,
                  self.basic, self.advanced, self.adv_reset, self.run_btn):
            w.setEnabled(not running)
        self.menuBar().setEnabled(not running)
        self.cancel_btn.setEnabled(running)

    # ---- settings --------------------------------------------------------
    def apply_config(self, cfg: RunConfig, include_files: bool = True) -> None:
        if include_files:
            for lst, paths in ((self.refs, cfg.references), (self.reads, cfg.reads)):
                lst.list.clear()
                lst._refresh_placeholder()
                lst.add_paths(paths)
            self._name_touched = self._output_touched = True
            self.name.setText(cfg.name)
            self.output.set_path(cfg.output_dir)
        self.threads.setValue(min(cfg.threads, self.threads.maximum()))
        self.basic.set_values(cfg.options)
        self.advanced.set_values(cfg.options)
        self._mode_changed()
        missing = [p for p in [*cfg.references, *cfg.reads] if not Path(p).is_file()]
        if include_files and missing:
            QMessageBox.warning(self, "Some files are missing",
                                "These files from the saved settings weren't found and were skipped:\n\n"
                                + "\n".join(missing))
        unknown = [k for k in cfg.options if self.schema.get(k) is None]
        if unknown:
            QMessageBox.warning(self, "Unknown options skipped", ", ".join(unknown))
        self._update_command()

    def _load_settings_dialog(self) -> None:
        start = self.prefs.value("settings_dir", str(Path.home()))
        path, _ = QFileDialog.getOpenFileName(
            self, "Open saved settings or a previous run (breseqy_run.json)", start,
            SETTINGS_FILTER + ";;All files (*)")
        if path:
            self.load_settings(path)

    def load_settings(self, path: str) -> None:
        try:
            cfg = RunConfig.from_dict(json.loads(Path(path).read_text()))
        except (OSError, ValueError, TypeError, KeyError) as exc:
            QMessageBox.warning(self, "Couldn't open settings", f"{path}\n\n{exc}")
            return
        self.prefs.setValue("settings_dir", str(Path(path).parent))
        self.apply_config(cfg)
        self.statusBar().showMessage(f"Loaded settings from {Path(path).name}", 5000)

    def _save_settings_dialog(self) -> None:
        start = Path(self.prefs.value("settings_dir", str(Path.home())))
        default = start / f"{self.name.text().strip() or 'breseq_run'}.breseqy.json"
        path, _ = QFileDialog.getSaveFileName(self, "Save settings", str(default), SETTINGS_FILTER)
        if path:
            Path(path).write_text(json.dumps(self._config().to_dict(), indent=2))
            self.prefs.setValue("settings_dir", str(Path(path).parent))
            self.statusBar().showMessage(f"Saved settings to {Path(path).name}", 5000)

    def _reset_options(self) -> None:
        self.basic.set_values({})
        self.advanced.set_values({})
        self._mode_changed()
        self._update_command()

    def _remember_options(self, cfg: RunConfig) -> None:
        # Options and processor count only; files differ run to run.
        self.prefs.setValue("last_options", json.dumps(cfg.options))
        self.prefs.setValue("last_threads", cfg.threads)

    def _restore_last_options(self) -> None:
        raw = self.prefs.value("last_options", "")
        if not raw:
            return
        try:
            opts = {k: v for k, v in json.loads(raw).items() if self.schema.get(k)}
        except ValueError:
            return
        # Don't carry over one-run conveniences like the read limit, or
        # option files that may have moved.
        opts.pop("limit_fold_coverage", None)
        opts = {k: v for k, v in opts.items() if self.schema.get(k).type not in ("file", "files")}
        self.basic.set_values(opts)
        self.advanced.set_values(opts)
        t = self.prefs.value("last_threads", 0, type=int)
        if t:
            self.threads.setValue(min(t, self.threads.maximum()))
        self._mode_changed()
        if opts:
            self.statusBar().showMessage("Restored options from your last run.", 6000)

    def _open_guide(self) -> None:
        guide = Path(__file__).resolve().parent.parent / "docs" / "guide.html"
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(guide)))

    def _open_licenses(self) -> None:
        import sys
        here = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parents[2] / "build"))
        lic = here / "licenses"
        if not lic.exists():
            QMessageBox.information(self, "Licenses", "breseqy is GPL-3.0-or-later. License files are "
                                    "collected when the app is built (packaging/collect_licenses.py).")
            return
        notices = lic / "THIRD_PARTY_NOTICES.md"
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(lic)))
        if notices.exists():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(notices)))

    def _about(self) -> None:
        v = self.engine.versions if self.engine else {}
        QMessageBox.about(
            self, "About breseqy",
            f"<b>breseqy {__version__}</b><br>A friendly front end for breseq.<br><br>"
            "Free software under the GNU GPL v3.0 or later.<br>"
            f"Bundled breseq {v.get('breseq', '?')} (Barrick lab, GPL), "
            f"bowtie2 {v.get('bowtie2', '?')} (GPL-3), R {v.get('R', '?')} (GPL), Qt (LGPL-3). "
            "See Help › Licenses.<br><br>"
            "If you use breseq, please cite:<br>Deatherage DE, Barrick JE (2014) "
            "Identification of mutations in laboratory-evolved microbes from "
            "next-generation sequencing data using breseq. "
            "<i>Methods Mol. Biol.</i> 1151:165–188.")

    # ---- actions -------------------------------------------------------
    def _start(self) -> None:
        if self.queue_tab.runner.is_running():
            QMessageBox.information(self, "Queue is running",
                                    "The queue is running a sample. Use “Add to queue” to run this after it, "
                                    "or pause the queue first.")
            return
        cfg = self._config()
        problems = cfg.validate()
        if problems:
            QMessageBox.warning(self, "Can't start yet", "\n\n".join(problems))
            return
        opts = cfg.options
        pf = preflight(cfg.references, cfg.reads, cfg.output_dir,
                       extra_references=[*opts.get("contig_reference", []),
                                         *opts.get("junction_only_reference", [])],
                       aligned_sam=bool(opts.get("aligned_sam")),
                       nanopore=bool(opts.get("nanopore")))
        if pf.errors():
            QMessageBox.warning(self, "Please fix these first", "\n\n".join(pf.errors()))
            return
        if pf.warnings():
            ans = QMessageBox.question(
                self, "Check before running",
                "\n\n".join(pf.warnings()) + "\n\nRun breseq anyway?")
            if ans != QMessageBox.Yes:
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
        self._remember_options(cfg)
        self.log.clear()
        for r in pf.references:
            self._append(f"Reference {Path(r.path).name}: {r.format}, {r.records} sequence(s), "
                         f"{r.length:,} bp, {r.cds:,} genes")
        for r in pf.reads:
            self._append(f"Reads {Path(r.path).name}: {r.format}, {r.size / 1e6:,.0f} MB, "
                         f"first read {r.first_read_length} bp")
        for i in pf.issues:
            if i.level == INFO:
                self._append(i.message)
        self.open_btn.setEnabled(False)
        self.breseq_btn.setEnabled(False)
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
        if self.queue_tab.runner.active:
            self.queue_tab.runner._next()   # the queue was waiting for this run
        self.progress.setRange(0, 1)
        self.progress.setValue(1 if status == "ok" else 0)
        out = Path(self.run.config.output_dir)
        has_results = (out / "output" / "index.html").exists()
        self.results_dir = out if has_results else None
        self.report_html = None
        self.breseq_btn.setEnabled(has_results)
        if status == "ok" and has_results:
            self._make_report(str(out), None, auto_open=self.auto_open.isChecked())
        elif status == "cancelled":
            self.stage.setText("Cancelled. Running again in the same folder resumes where it stopped.")
        elif status != "ok":
            self.stage.setText(f"breseq stopped with an error (code {code}). See the log below.")

    # ---- report ----------------------------------------------------------
    def _report_existing_dialog(self) -> None:
        start = self.prefs.value("results_dir", str(Path.home()))
        d = QFileDialog.getExistingDirectory(
            self, "Choose a breseq results folder (the one containing output/)", start)
        if not d:
            return
        root = Path(d).parent if Path(d).name == "output" else Path(d)
        if not (root / "output").is_dir() and not (root / "data" / "annotated.gd").exists():
            QMessageBox.warning(self, "Not a breseq folder",
                                f"{d} doesn't contain breseq results (no output/ folder).")
            return
        self.prefs.setValue("results_dir", str(root.parent))
        reference = None
        if find_run_reference(root) is None:
            QMessageBox.information(
                self, "Reference needed",
                "This folder has no data/reference.gff3, so breseqy needs the GenBank file that was used "
                "as the reference for this run. Choose it next.")
            reference, _ = QFileDialog.getOpenFileName(self, "Choose the reference GenBank file", str(root),
                                                       REF_FILTER)
            if not reference:
                return
        self.results_dir = root
        self.breseq_btn.setEnabled((root / "output" / "index.html").exists())
        self._make_report(str(root), reference, auto_open=True)

    def _make_report(self, run_dir: str, reference: str | None, auto_open: bool) -> None:
        if self._report_thread and self._report_thread.isRunning():
            QMessageBox.information(self, "Busy", "A report is already being made. Please wait.")
            return
        self.open_btn.setEnabled(False)
        self.progress.setRange(0, 0)
        self.stage.setText("Making the breseqy report (gene and protein drawings)…")
        self._append(f"Making breseqy report for {run_dir}")
        self._auto_open_report = auto_open

        def progress(msg, i, n):
            if n > 4:
                self.progress.setRange(0, n)
                self.progress.setValue(i)
            self.stage.setText(f"Making the report: {msg}")

        ask_interpro_once(self, self.prefs)
        self._report_thread = start_report(self, run_dir, reference, progress, self._report_done, self._report_failed,
                                           interpro=load_interpro(self.prefs))

    def _report_done(self, res) -> None:
        self.progress.setRange(0, 1)
        self.progress.setValue(1)
        self.report_html = res.html
        self.open_btn.setEnabled(True)
        for n in res.notes:
            self._append("Note: " + n)
        self._append(f"Report: {res.n_mutations} mutations, {res.n_other} other evidence items -> {res.html}")
        self.stage.setText(f"Finished! {res.n_mutations} mutations. Click “Open report” to see them.")
        if self._auto_open_report:
            self._open_results()

    def _report_failed(self, msg: str) -> None:
        self.progress.setRange(0, 1)
        self.progress.setValue(0)
        self._append(msg)
        self.open_btn.setEnabled(False)
        first = msg.splitlines()[0]
        self.stage.setText("The report couldn't be made. breseq's own page is still available.")
        QMessageBox.warning(self, "Report not made", first if len(msg) < 400 else first + "\n\nDetails are in the log.")

    def _open_results(self) -> None:
        if self.report_html and Path(self.report_html).exists():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.report_html)))
        else:
            self._open_breseq_page()

    def _open_breseq_page(self) -> None:
        if self.results_dir:
            index = self.results_dir / "output" / "index.html"
            if index.exists():
                QDesktopServices.openUrl(QUrl.fromLocalFile(str(index)))

    def closeEvent(self, e) -> None:
        qr = self.queue_tab.runner
        if qr.is_running():
            ans = QMessageBox.question(self, "The queue is running",
                                       "Stop the current sample and quit? It will resume next time you start "
                                       "the queue.")
            if ans != QMessageBox.Yes:
                e.ignore()
                return
            if qr.run:
                qr.run.cancel()
                qr.run.proc.waitForFinished(8000)
            self.queue_tab.queue.update(qr.current, status="queued", message="stopped when breseqy quit")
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
    app.setOrganizationName("breseqy")
    app.setApplicationVersion(__version__)
    need = None
    try:
        engine, err = find_engine(), ""
    except EngineNeedsSetup as exc:
        engine, err, need = None, "", exc
    except EngineNotFound as exc:
        engine, err = None, str(exc)
    win = MainWindow(engine, err)
    win.show()
    if need is not None:
        win.setup_engine(need)
    return app.exec()
