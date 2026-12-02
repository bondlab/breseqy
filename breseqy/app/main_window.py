"""breseqy main window: configure and run one breseq job."""
from __future__ import annotations

import json
import os
import re
import shlex
import shutil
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
from breseqy.app.widgets import FileList, FolderPicker, StatusDot, open_path
from breseqy.engine.genbank_check import check_reference
from breseqy.engine.inputs import INFO, list_mounts, copy_files, drive_info, preflight, verify_reads
from breseqy.engine.locate import Engine, EngineNeedsSetup, EngineNotFound, find_engine, install_engine
from breseqy.engine.runner import BreseqRun, RunConfig
from breseqy.engine.schema import load_schema
from breseqy.app.preferences import PreferencesDialog, ask_interpro_once, load_interpro
from breseqy.app.report_worker import run_in_thread, start_report
from breseqy.app.compare_tab import CompareTab
from breseqy.app.queue_tab import QueueTab
from breseqy.report.interpro import check_connection
from breseqy.report.qc import run_qc
from breseqy.report.reference import find_run_reference, table_number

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
        self.resize(1000, 920)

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
        self.domain_btn = QPushButton("Configure Domain Search…")
        self.domain_btn.setToolTip("Turn protein-domain lookups (InterPro, EMBL-EBI) on or off, and set the "
                                   "email address InterProScan needs for proteins InterPro hasn't seen. "
                                   "Same as breseqy › Preferences")
        self.domain_btn.clicked.connect(self._open_preferences)
        self.domain_dot = StatusDot()
        self.domain_status = QLabel()
        dom = QHBoxLayout()
        dom.setContentsMargins(8, 0, 0, 4)
        dom.addWidget(self.domain_btn)
        dom.addWidget(self.domain_dot)
        dom.addWidget(self.domain_status, 1)
        bl.addLayout(dom)
        self.keep_awake = QCheckBox("Keep this Mac awake while breseq runs")
        self.keep_awake.setChecked(self.prefs.value("keep_awake", True, type=bool))
        self.keep_awake.toggled.connect(lambda v: self.prefs.setValue("keep_awake", v))
        self.keep_awake.setToolTip("Stops the Mac going to sleep during a run or a queue (macOS ‘caffeinate’). "
                                   "The screen can still turn off. Sleep is allowed again as soon as breseq "
                                   "finishes. On a laptop, keep it plugged in.")
        ka = QHBoxLayout()
        ka.setContentsMargins(8, 0, 0, 4)
        ka.addWidget(self.keep_awake)
        self.save_unmapped = QCheckBox("Save reads that don't match the reference")
        self.save_unmapped.setChecked(self.prefs.value("save_unmapped", True, type=bool))
        self.save_unmapped.toggled.connect(lambda v: self.prefs.setValue("save_unmapped", v))
        self.save_unmapped.setToolTip(
            "Copies the reads breseq couldn't place on the reference to a folder ‘unmapped_reads’ in the "
            "results, with a README. breseqy also checks them for DNA that's missing from your reference "
            "(a plasmid, phage or inserted DNA), pieces that DNA together into contigs you can BLAST, and says "
            "so at the top of the report. Use the reads to assemble the extra DNA or to map to a plasmid.")
        ka.addSpacing(24)
        ka.addWidget(self.save_unmapped)
        ka.addStretch()
        bl.addLayout(ka)
        self.basic.fields["polymorphism"].changed.connect(self._mode_changed)

        self.adv_toggle = QToolButton()
        self.adv_toggle.setCheckable(True)
        self.adv_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.adv_toggle.setArrowType(Qt.RightArrow)
        self.adv_toggle.setStyleSheet("QToolButton { border: none; font-weight: 600; }")
        self.adv_toggle.toggled.connect(self._toggle_advanced)
        self.adv_toggle.setToolTip("Show or hide every other breseq option, grouped in tabs. A tab title "
                                   "gets a • when something in it is changed from the default")
        self.adv_reset = QPushButton("Reset advanced to defaults")
        self.adv_reset.setToolTip("Put every advanced option back to breseq's default (the basic options "
                                  "and your files are kept)")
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
        self.run_btn.setToolTip("Check the files, test the domain search, then start breseq with the "
                                "settings above. Progress and messages appear below")
        self.run_btn.clicked.connect(self._start)
        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.setToolTip("Stop the breseq run. Finished steps are kept, so running again in the "
                                   "same folder picks up where it stopped")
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
        self.auto_open.setToolTip("Open the breseqy report in your web browser as soon as the run and "
                                  "report are finished")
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
        self.log.setMinimumHeight(180)
        self.log.setToolTip("Messages from breseq and breseqy (the same text is saved in the results "
                            "folder as breseqy_run.log)")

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
        from breseqy.app.newgenome_tab import NewGenomeTab
        self.newgenome_tab = NewGenomeTab(self)
        self.tabs.addTab(self.newgenome_tab, "New genome")
        from breseqy.app.troubleshoot_tab import TroubleshootTab
        self.troubleshoot_tab = TroubleshootTab(self)
        self.tabs.addTab(self.troubleshoot_tab, "Troubleshooting")
        self.tabs.setTabToolTip(self.tabs.count() - 1, "Make a GenBank file of the sequenced strain from a "
                                                       "finished run, and check it")
        split.addWidget(self.tabs)
        split.addWidget(bottom)
        split.setStretchFactor(0, 4)
        split.setStretchFactor(1, 1)
        split.setSizes([620, 270])   # log 1.5x the old 180 px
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
        self._domain_thread = None
        self.check_domains(None, quiet=True)   # show the dot's state at launch, without asking anything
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
        a.triggered.connect(self._open_preferences)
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
        a = QAction("Save Diagnostics…", self)
        a.setToolTip("Make a zip of the last run's log, settings and versions to send to whoever helps you "
                      "(never reads, the genome or email addresses).")
        a.triggered.connect(self._save_diagnostics)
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

    # ---- protein-domain search (InterPro) --------------------------------
    def _open_preferences(self) -> None:
        if PreferencesDialog(self.prefs, self).exec():
            self.check_domains(None, quiet=True)

    def check_domains(self, then, quiet: bool = False) -> None:
        """Test InterPro with a known protein, show the result as a dot, then call then().

        With lookups turned off there's nothing to test: grey dot, carry on. If the test fails and
        quiet is False, ask whether to configure it again (re-test), run without domains, or cancel.
        """
        if not self.interpro_settings().online:
            self.domain_dot.set_state("off", "Protein-domain lookups are off. Reports show only the "
                                             "annotations in your GenBank file.")
            self.domain_status.setText("off")
            if then:
                then()
            return
        if self._domain_thread is not None and self._domain_thread.isRunning():
            return
        self.domain_dot.set_state("checking", "Checking InterPro…")
        self.domain_status.setText("checking InterPro…")

        def done(result):
            ok, msg = result
            self._domain_msg = msg
            self.domain_dot.set_state("ok" if ok else "fail", msg)
            self.domain_status.setText("InterPro reachable" if ok else "InterPro not reachable")
            if not quiet:
                self._append(msg)
            if ok or quiet:
                if then:
                    then()
                return
            box = QMessageBox(self)
            box.setIcon(QMessageBox.Warning)
            box.setWindowTitle("Protein-domain search isn't working")
            box.setText("breseqy couldn't get protein domains from InterPro.")
            box.setInformativeText(msg + "\n\nDo you want to configure the domain search again? "
                                   "You can also run without it: the report then shows only the "
                                   "annotations in your GenBank file, and you can remake it later.")
            again = box.addButton("Configure Again…", QMessageBox.AcceptRole)
            anyway = box.addButton("Run Without Domains", QMessageBox.DestructiveRole)
            box.addButton(QMessageBox.Cancel)
            box.setDefaultButton(again)
            box.exec()
            if box.clickedButton() is again:
                if PreferencesDialog(self.prefs, self).exec():
                    self.check_domains(then)
                else:
                    self._domain_check_cancelled()
            elif box.clickedButton() is anyway:
                if then:
                    then()
            else:
                self._domain_check_cancelled()

        def failed(tb):
            done((False, "The InterPro check crashed: " + tb.strip().splitlines()[-1]))

        if not quiet:
            self.stage.setText("Checking the protein-domain search (InterPro)…")
        self._domain_thread = run_in_thread(self, lambda p: check_connection(timeout=15), done, failed)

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
        open_path(str(guide))

    def _open_licenses(self) -> None:
        import sys
        here = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parents[2] / "build"))
        lic = here / "licenses"
        if not lic.exists():
            QMessageBox.information(self, "Licenses", "breseqy is GPL-3.0-or-later. License files are "
                                    "collected when the app is built (packaging/collect_licenses.py).")
            return
        notices = lic / "THIRD_PARTY_NOTICES.md"
        open_path(str(lic))
        if notices.exists():
            open_path(str(notices))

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
        if not self.fix_references():
            return
        cfg = self._config()          # a reference may have been swapped for its fixed copy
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
        self.run_btn.setEnabled(False)
        state = {"cfg": cfg}

        def go():
            self.run_btn.setEnabled(True)
            self._launch(state["cfg"], pf)

        def reads_ok(bad):
            if bad:
                self._domain_check_cancelled()
                QMessageBox.critical(self, "A read file is damaged",
                                     "\n\n".join(b.message for b in bad) + "\n\nbreseq would fail on this "
                                     "file, usually hours into the run, so it wasn't started.")
                return
            self.check_reads_match_reference(state["cfg"], reference_ok)

        def reference_ok(ok):
            if not ok:
                self._domain_check_cancelled()
                return
            self.check_domains(go)

        def reads_local(ok):
            if not ok:
                self._domain_check_cancelled()
                return
            state["cfg"] = self._config()        # read paths may now point at local copies
            self._remember_options(state["cfg"])
            self.verify_read_files(state["cfg"].reads, reads_ok)

        self.offer_local_copy(cfg.reads, Path(cfg.output_dir), reads_local)

    # ---- input repairs and checks -----------------------------------------
    def _reference_lists(self) -> list:
        """Every place a reference file can be chosen: main list, contig and junction-only lists."""
        lists = [self.refs]
        for key in ("contig_reference", "junction_only_reference"):
            for _, form in self.advanced.forms:
                if key in form.fields:
                    lists.append(form.fields[key].w)
        return lists

    def fix_references(self) -> bool:
        """Check GenBank and FASTA references for problems and offer to save fixed copies
        (NAME_breseqy.gbk / .fasta). Sequence names are checked across all reference files.

        Returns False if the user cancelled. Swaps fixed copies into the file lists, so the queue
        and saved settings use them too.
        """
        taken: set[str] = set()
        code = table_number(self._options().get("genetic_code"))
        for lst in self._reference_lists():
            for path in list(lst.paths()):
                try:
                    check = check_reference(path, taken, code)
                except OSError:
                    continue      # preflight reports unreadable files
                if check is None or check.ok:
                    continue
                dest = check.fixed_path()
                earlier = None
                try:
                    if (dest != Path(path) and dest.exists() and dest.stat().st_mtime >= Path(path).stat().st_mtime
                            and check_reference(dest, set(), code).ok):
                        earlier = dest
                except OSError:
                    earlier = None
                box = QMessageBox(self)
                box.setIcon(QMessageBox.Warning)
                box.setWindowTitle("Problems in the reference file")
                if all(p.kind == "genetic_code" for p in check.problems):
                    box.setIcon(QMessageBox.Question)
                    box.setText(f"You chose genetic code {code} (Advanced › Reference), but genes in "
                                f"{Path(path).name} don't say which code they use:")
                else:
                    box.setText(f"breseqy found problems in {Path(path).name} that can make breseq fail or "
                                "mix up genes:")
                more = (f"\n\nYou fixed this file before: {dest.name} is next to it and has no problems. "
                        "Use that copy (recommended), or make a new one." if earlier else
                        f"\n\nbreseqy can fix these and save a copy as {dest.name} next to the original (the "
                        "original isn't changed). The copy is used for this run and can be used again later.")
                box.setInformativeText(check.summary() + more)
                use_old = box.addButton("Use the Fixed Copy", QMessageBox.AcceptRole) if earlier else None
                fix = box.addButton("Fix Again" if earlier else "Fix and Use the Copy",
                                    QMessageBox.ActionRole if earlier else QMessageBox.AcceptRole)
                asis = box.addButton("Use As It Is", QMessageBox.DestructiveRole)
                box.addButton(QMessageBox.Cancel)
                box.setDefaultButton(use_old or fix)
                box.exec()
                clicked = box.clickedButton()
                if clicked is asis:
                    self._append(f"Using {Path(path).name} unchanged despite: " + "; ".join(
                        p.message for p in check.problems))
                    continue
                if use_old is not None and clicked is use_old:
                    lst.replace_path(path, str(earlier))
                    self._append(f"Using the fixed copy made earlier: {earlier}")
                    continue
                if clicked is not fix:
                    return False
                try:
                    out = check.write_fixed(dest)
                except OSError:
                    # original folder not writable: put the copy with the results instead
                    folder = Path(self.output.path() or Path.home())
                    folder.mkdir(parents=True, exist_ok=True)
                    out = check.write_fixed(folder / dest.name)
                lst.replace_path(path, str(out))
                self._append(f"Fixed {Path(path).name} -> {out} ({len(check.problems)} problem(s)).")
        return True

    def offer_local_copy(self, reads: list[str], out_dir: Path, then) -> None:
        """Reads on a network, external or cloud drive: offer to copy them to this Mac first, since
        breseq reads them for hours and a drive that disconnects or sleeps makes it fail.
        Calls then(True) to carry on (with self.reads updated if copied) or then(False) if cancelled."""
        mounts = list_mounts()
        risky = [(r, d) for r in reads if (d := drive_info(r, mounts)).risky]
        out_drive = drive_info(out_dir if out_dir.exists() else out_dir.parent, mounts)
        if out_drive.risky:
            self._append(f"Note: results are being saved on {out_drive.describe()}. Keep it connected "
                         "during the run; breseq writes there constantly.")
        if not risky:
            then(True)
            return
        places = sorted({d.describe() for _, d in risky})
        size = sum(Path(r).stat().st_size for r, _ in risky if Path(r).exists())
        dest = out_dir / "reads"
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Warning)
        box.setWindowTitle("Read files aren't on this Mac")
        box.setText(f"{len(risky)} read file{'s are' if len(risky) != 1 else ' is'} on {' and '.join(places)}.")
        box.setInformativeText(
            "breseq reads them for the whole run. If the drive disconnects, goes to sleep, or a cloud file "
            "is still downloading, breseq fails partway through.\n\n"
            f"Copy them to this Mac first ({size / 1e9:.1f} GB, into {dest})? The copies are used for this run; "
            "your originals aren't touched.")
        copy = box.addButton("Copy to This Mac", QMessageBox.AcceptRole)
        box.addButton("Use Them Where They Are", QMessageBox.DestructiveRole)
        cancel = box.addButton(QMessageBox.Cancel)
        box.setDefaultButton(copy)
        box.exec()
        if box.clickedButton() is cancel:
            then(False)
            return
        if box.clickedButton() is not copy:
            self._append("Reading files from " + ", ".join(places) + "; keep it connected during the run.")
            then(True)
            return
        try:
            free = shutil.disk_usage(out_dir if out_dir.exists() else out_dir.parent).free
        except OSError:
            free = None
        if free is not None and free < size * 1.1:
            QMessageBox.warning(self, "Not enough space", f"Copying needs {size / 1e9:.1f} GB, but only "
                                f"{free / 1e9:.1f} GB is free where the results are saved.")
            then(False)
            return

        def prog(msg, i, n):
            self.progress.setRange(0, n)
            self.progress.setValue(i)
            self.stage.setText(msg + "…")

        def done(new_paths):
            self.progress.setRange(0, 1)
            self.progress.setValue(0)
            # swapping in the copies must not re-suggest the sample name or results folder from the
            # copies' location (that put results inside RESULTS/reads/breseq_NAME)
            keep_name, keep_out = self.name.text(), self.output.path()
            touched = self._name_touched, self._output_touched
            self._name_touched = self._output_touched = True
            for (old, _), new in zip(risky, new_paths):
                self.reads.replace_path(old, new)
            self._name_touched, self._output_touched = touched
            self.name.setText(keep_name)
            self.output.set_path(keep_out)
            self._append(f"Copied {len(new_paths)} read file(s) to {dest}.")
            then(True)

        def failed(tb):
            self.progress.setRange(0, 1)
            QMessageBox.warning(self, "Copy failed", "The read files couldn't be copied:\n\n" +
                                tb.strip().splitlines()[-1])
            then(False)

        self._copy_thread = run_in_thread(self, lambda p: copy_files([r for r, _ in risky], dest, p),
                                          done, failed, prog)

    def verify_read_files(self, paths: list[str], then) -> None:
        """Read every read file to the end in the background (files already checked are skipped),
        then call then(list of failed ReadCheck)."""
        self.progress.setRange(0, 100)
        self.stage.setText("Checking read files…")

        def prog(msg, i, n):
            self.progress.setRange(0, n)
            self.progress.setValue(i)
            self.stage.setText(msg + "…")

        def done(results):
            self.progress.setRange(0, 1)
            self.progress.setValue(0)
            new = [r for r in results if r.ok and not r.cached]
            if new:
                self._append("Read files checked: " + ", ".join(
                    f"{Path(r.path).name} ({r.reads:,} reads)" for r in new))
            then([r for r in results if not r.ok])

        def failed(tb):
            self._append("Read file check crashed (continuing): " + tb.strip().splitlines()[-1])
            done([])

        self._reads_thread = run_in_thread(self, lambda p: verify_reads(paths, p), done, failed, prog)

    def check_reads_match_reference(self, cfg: RunConfig, then) -> None:
        """Sample ~20,000 reads and see how much of their DNA is in the reference (about a second);
        before a long run, warn if it's low. Calls then(True) to carry on, then(False) if cancelled."""
        from breseqy.engine.refmatch import check_reference_match, mapping_references
        refs = mapping_references(cfg)
        self.stage.setText("Checking that the reads match the reference…")
        self.progress.setRange(0, 0)

        def done(m):
            self.progress.setRange(0, 1)
            self.progress.setValue(0)
            self._refmatch_msg = m.summary()
            self._append(m.summary())
            if not m.suspicious:
                then(True)
                return
            box = QMessageBox(QMessageBox.Warning, "Is this the right reference?", m.warning(), parent=self)
            box.setInformativeText("Check the reference and read files, or run anyway.")
            run = box.addButton("Run Anyway", QMessageBox.AcceptRole)
            cancel = box.addButton(QMessageBox.Cancel)
            box.setDefaultButton(cancel)
            box.exec()
            ok = box.clickedButton() is run
            self._append("Running anyway despite the low match." if ok else "Not started: reads don't match the reference.")
            then(ok)

        def failed(tb):
            self._append("Reference check crashed (continuing): " + tb.strip().splitlines()[-1])
            then(True)

        self._refmatch_thread = run_in_thread(self, lambda p: check_reference_match(cfg.reads, refs), done, failed)

    def _domain_check_cancelled(self) -> None:
        self.stage.setText("Ready.")
        self.run_btn.setEnabled(self.engine is not None and not (self.run and self.run.is_running()))

    def _launch(self, cfg: RunConfig, pf) -> None:
        self.log.clear()
        if getattr(self, "_refmatch_msg", ""):
            self._append(self._refmatch_msg)
            self._refmatch_msg = ""
        if self.interpro_settings().online and getattr(self, "_domain_msg", ""):
            self._append(self._domain_msg)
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
        self.run.keep_awake = self.keep_awake.isChecked()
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
            self._report_qc(out)
            self._make_report(str(out), None, auto_open=self.auto_open.isChecked())
        elif status == "cancelled":
            self.stage.setText("Cancelled. Running again in the same folder resumes where it stopped.")
        elif status != "ok":
            self._explain_failure(self.run.explanation)

    def _explain_failure(self, why) -> None:
        """Say why breseq stopped: status line, and a dialog that doesn't block anything else."""
        if why is None:
            self.stage.setText("breseq stopped with an error. See the log below.")
            return
        self.stage.setText(f"breseq stopped: {why.short}. See the log below.")
        box = QMessageBox(QMessageBox.Warning, "breseq stopped", why.cause, QMessageBox.Close, self)
        info = f"What to do: {why.fix}"
        if why.known:
            box.setDetailedText(f"From the log:\n{why.evidence}")
        else:
            info += f"\n\nLast lines of the log:\n{why.evidence}"
        box.setInformativeText(info)
        diag = box.addButton("Save Diagnostics…", QMessageBox.ActionRole)
        diag.clicked.connect(self._save_diagnostics)
        box.setModal(False)
        box.show()
        self._fail_box = box

    def _diagnostics_run_dir(self) -> Path | None:
        """The results folder of the run just made or opened, else the one in the form."""
        for cand in (self.results_dir, self.run.config.output_dir if self.run else None, self.output.path()):
            if cand and ((Path(cand) / "breseqy_run.json").exists() or (Path(cand) / "output").is_dir()):
                return Path(cand)
        return None

    def _save_diagnostics(self) -> None:
        from breseqy.engine.diagnostics import make_diagnostics, reveal
        run_dir = self._diagnostics_run_dir()
        if run_dir is None:
            d = QFileDialog.getExistingDirectory(self, "Choose the results folder of the run to describe",
                                                 self.prefs.value("results_dir", str(Path.home())))
            run_dir = Path(d) if d else None
        prefs = {k: self.prefs.value(k) for k in self.prefs.allKeys()}
        desktop = Path.home() / "Desktop"
        try:
            path = make_diagnostics(desktop if desktop.is_dir() else Path.home(), run_dir, prefs,
                                    getattr(self.engine, "versions", None), str(getattr(self.engine, "root", "")))
        except OSError as exc:
            QMessageBox.warning(self, "Couldn't save diagnostics", str(exc))
            return
        self._append(f"Saved diagnostics: {path} (no reads, genome or email addresses inside).")
        reveal(path)

    def check_last_crash(self) -> None:
        """If breseqy stopped while making a report last time, switch to SVG-only figures and say so."""
        from breseqy.app.report_worker import crashed_reports
        runs = crashed_reports()
        if not runs:
            return
        self.prefs.setValue("report_figures", False)
        self._append("breseqy stopped unexpectedly while making a report for: " + ", ".join(runs))
        QMessageBox.warning(
            self, "breseqy stopped while making a report",
            "breseqy closed unexpectedly while making a report last time"
            f" ({Path(runs[-1]).name}).\n\nTo be safe, reports will now save figures as SVG only (no PNG or PDF "
            "copies); they look the same in the browser. Make the report again with File › Make Report for an "
            "Existing breseq Folder.\n\nYou can turn PNG/PDF figures back on in Preferences › Reports. If this "
            "keeps happening, choose Help › Save Diagnostics and send the zip.")

    def _report_qc(self, out: Path) -> None:
        qc = run_qc(out / "output" / "summary.json")
        for line in qc.info:
            self._append(line)
        if qc.warnings:
            for w in qc.warnings:
                self._append("WARNING: " + w)
            # not modal: the report is built meanwhile, even if nobody is at the Mac
            box = QMessageBox(QMessageBox.Warning, "Check these results", "\n\n".join(qc.warnings) +
                              "\n\n(This is also listed at the top of the report.)", QMessageBox.Ok, self)
            box.setModal(False)
            box.show()
            self._qc_box = box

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
                                           save_unmapped=self.save_unmapped.isChecked(),
                                           genetic_code=table_number(self._options().get("genetic_code")),
                                           interpro=load_interpro(self.prefs),
                                           figures=self.prefs.value("report_figures", True, type=bool))

    def _report_done(self, res) -> None:
        self.progress.setRange(0, 1)
        self.progress.setValue(1)
        self.prefs.setValue("last_report_run", str(Path(res.out_dir).parent))   # New genome starts from it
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
            open_path(str(self.report_html))
        else:
            self._open_breseq_page()

    def _open_breseq_page(self) -> None:
        if self.results_dir:
            index = self.results_dir / "output" / "index.html"
            if index.exists():
                open_path(str(index))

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
    from breseqy.report.export import install_main_thread_drawing
    install_main_thread_drawing()             # figures are drawn on this (the GUI) thread, never in the background
    win = MainWindow(engine, err)
    win.show()
    win.check_last_crash()
    if need is not None:
        win.setup_engine(need)
    return app.exec()
