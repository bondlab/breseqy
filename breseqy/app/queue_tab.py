"""Queue tab: batches of samples run one after another, then compared."""
from __future__ import annotations

import copy
import time
from pathlib import Path

from PySide6.QtCore import QObject, Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QDialog, QDialogButtonBox, QFileDialog, QFormLayout, QHBoxLayout,
    QHeaderView, QLabel, QLineEdit, QMessageBox, QPushButton, QTableWidget, QTableWidgetItem, QVBoxLayout,
    QWidget,
)

from breseqy.app.report_worker import run_in_thread, start_report
from breseqy.app.widgets import FolderPicker, is_dark, open_path
from breseqy.engine.inputs import list_mounts, drive_info
from breseqy.engine.queue import Job, JobQueue, group_reads
from breseqy.engine.runner import BreseqRun, RunConfig
from breseqy.report.qc import run_qc

READS_EXT = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
STATUS_TEXT = {"queued": "Waiting", "running": "Running breseq", "reporting": "Making report",
               "done": "Done", "failed": "Failed", "cancelled": "Cancelled"}


class BatchDialog(QDialog):
    """Pick read files or a folder; files are grouped into samples (R1/R2, lanes)."""

    def __init__(self, template: RunConfig, start_dir: str, parent=None):
        super().__init__(parent)
        self.template = template
        self.setWindowTitle("Add a batch of samples")
        self.resize(820, 560)
        refs = ", ".join(Path(r).name for r in template.references) or "none chosen yet"
        info = QLabel(f"All samples use the reference and options from the <b>New run</b> tab "
                      f"(reference: {refs}). Read files are grouped into samples automatically; "
                      f"edit names if needed.")
        info.setWordWrap(True)
        add_files = QPushButton("Add read files…")
        add_files.setToolTip("Pick FASTQ files; R1/R2 pairs and lanes of one sample are grouped automatically")
        add_files.clicked.connect(self._add_files)
        add_folder = QPushButton("Add a folder of reads…")
        add_folder.setToolTip("Add every FASTQ file in a folder (one sample per file name, R1/R2 grouped)")
        add_folder.clicked.connect(self._add_folder)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Use", "Sample name", "Read files"])
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.out = FolderPicker("Folder to hold one results folder per sample")
        self.out.set_path(start_dir)
        self.batch = QLineEdit(time.strftime("batch %Y-%m-%d %H%M"))
        self.compare = QCheckBox("Compare the samples when they have all finished")
        self.compare.setChecked(True)
        self.compare.setToolTip("When every sample in this batch is done, build one comparison report "
                                "showing shared mutations and genes hit in more than one sample")
        form = QFormLayout()
        form.addRow("Save results in:", self.out)
        form.addRow("Batch name:", self.batch)
        form.addRow("", self.compare)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.button(QDialogButtonBox.Ok).setText("Add to queue")
        buttons.button(QDialogButtonBox.Ok).setToolTip("Add the ticked samples to the queue (they start when "
                                                       "you press Start queue)")
        buttons.accepted.connect(self._accept)
        buttons.rejected.connect(self.reject)
        row = QHBoxLayout()
        row.addWidget(add_files)
        row.addWidget(add_folder)
        row.addStretch()
        lay = QVBoxLayout(self)
        lay.addWidget(info)
        lay.addLayout(row)
        lay.addWidget(self.table, 1)
        lay.addLayout(form)
        lay.addWidget(buttons)
        self.files: list[str] = []
        self.samples: list[tuple[str, list[str]]] = []

    def _add_files(self) -> None:
        files, _ = QFileDialog.getOpenFileNames(self, "Choose read files", str(Path.home()),
                                                "Sequencing reads (*.fastq *.fq *.fastq.gz *.fq.gz)")
        self._extend(files)

    def _add_folder(self) -> None:
        d = QFileDialog.getExistingDirectory(self, "Choose a folder of read files", str(Path.home()))
        if d:
            self._extend([str(p) for p in sorted(Path(d).iterdir()) if p.name.lower().endswith(READS_EXT)])
            if not self.out.path() or self.out.path() == str(Path.home()):
                self.out.set_path(str(Path(d) / "breseq_results"))

    def add_paths(self, paths: list[str]) -> None:
        self._extend(paths)

    def _extend(self, paths: list[str]) -> None:
        self.files = sorted(set(self.files) | set(paths))
        self.samples = group_reads(self.files)
        self.table.setRowCount(len(self.samples))
        for i, (name, files) in enumerate(self.samples):
            use = QTableWidgetItem()
            use.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
            use.setCheckState(Qt.Checked)
            self.table.setItem(i, 0, use)
            self.table.setItem(i, 1, QTableWidgetItem(name))
            fi = QTableWidgetItem(", ".join(Path(f).name for f in files))
            fi.setFlags(Qt.ItemIsEnabled)
            fi.setToolTip("\n".join(files))
            self.table.setItem(i, 2, fi)
        self.table.resizeColumnToContents(0)
        self.table.resizeColumnToContents(1)

    def configs(self) -> list[tuple[str, RunConfig]]:
        out = []
        parent = Path(self.out.path())
        for i, (_, files) in enumerate(self.samples):
            if self.table.item(i, 0).checkState() != Qt.Checked:
                continue
            name = self.table.item(i, 1).text().strip() or f"sample_{i + 1}"
            cfg = copy.deepcopy(self.template)
            cfg = RunConfig(cfg.references, files, str(parent / name), name, cfg.threads, cfg.options)
            out.append((name, cfg))
        return out

    def _accept(self) -> None:
        if not self.template.references:
            QMessageBox.warning(self, "No reference", "Choose a reference genome on the New run tab first.")
            return
        cfgs = self.configs()
        if not cfgs:
            QMessageBox.warning(self, "No samples", "Add read files and tick at least one sample.")
            return
        if not self.out.path():
            QMessageBox.warning(self, "No folder", "Choose where to save the results.")
            return
        names = [n for n, _ in cfgs]
        if len(set(names)) != len(names):
            QMessageBox.warning(self, "Duplicate names", "Each sample needs a different name.")
            return
        problems = [p for _, c in cfgs for p in c.validate()]
        if problems:
            QMessageBox.warning(self, "Please fix these first", "\n\n".join(dict.fromkeys(problems)))
            return
        self.accept()


class QueueRunner(QObject):
    """Runs queued jobs one at a time: breseq, then the report; compares finished batches."""
    changed = Signal()
    log = Signal(str)
    stage = Signal(str, int, int)
    idle = Signal()
    compared = Signal(str)        # path of a comparison report

    def __init__(self, queue: JobQueue, engine_fn, interpro_fn, busy_fn, parent=None):
        super().__init__(parent)
        self.queue = queue
        self.engine_fn, self.interpro_fn, self.busy_fn = engine_fn, interpro_fn, busy_fn
        self.active = False
        self.current: Job | None = None
        self.run: BreseqRun | None = None
        self._threads = []
        self.keep_awake_fn = lambda: False
        self.save_unmapped_fn = lambda: True
        self.report_done_fn = lambda res: None
        self.figures_fn = lambda: True

    def start(self) -> None:
        self.active = True
        self._next()

    def pause(self) -> None:
        self.active = False
        self.changed.emit()

    def cancel_current(self) -> None:
        if self.run and self.run.is_running():
            self.run.cancel()

    def is_running(self) -> bool:
        return self.current is not None

    def _next(self) -> None:
        if not self.active or self.current is not None:
            return
        if self.busy_fn():
            self.log.emit("Queue is waiting for the current single run to finish.")
            return
        job = self.queue.next_queued()
        if job is None:
            self.active = False
            self.changed.emit()
            self.idle.emit()
            return
        engine = self.engine_fn()
        if engine is None:
            self.active = False
            self.log.emit("breseq isn't set up yet; the queue will wait.")
            return
        self.current = job
        self.queue.update(job, status="running", started=time.strftime("%Y-%m-%d %H:%M"), message="")
        self.changed.emit()
        self.log.emit(f"=== Queue: starting {job.name} ===")
        self.run = BreseqRun(engine, job.run_config, self)
        self.run.keep_awake = self.keep_awake_fn()
        self.run.output.connect(self.log)
        self.run.stage_changed.connect(lambda n, i, t: self.stage.emit(f"{job.name}: {n}", i, t))
        self.run.finished.connect(self._breseq_done)
        self.run.start()

    def _breseq_done(self, code: int, status: str) -> None:
        job = self.current
        if status != "ok":
            self.queue.update(job, status="failed" if status == "failed" else "cancelled", exit_code=code,
                              finished=time.strftime("%Y-%m-%d %H:%M"),
                              message=(self.run.explanation.short if self.run and self.run.explanation
                                       else "breseq stopped; see the log") if status == "failed" else "")
            if status == "cancelled":
                self.active = False
            self._finish_job()
            return
        qc = run_qc(Path(job.output_dir) / "output" / "summary.json")
        for line in qc.info + [f"WARNING ({job.name}): {w}" for w in qc.warnings]:
            self.log.emit(line)
        self.queue.update(job, status="reporting", exit_code=code,
                          message="check: " + qc.warnings[0].split(".")[0] if qc.warnings else "")
        self.changed.emit()

        def done(res):
            self.queue.update(job, status="done", report_html=str(res.html), finished=time.strftime("%Y-%m-%d %H:%M"))
            self.report_done_fn(res)
            self._finish_job()

        def failed(msg):
            self.log.emit(msg)
            self.queue.update(job, status="done", finished=time.strftime("%Y-%m-%d %H:%M"),
                              message="breseq finished but the breseqy report failed")
            self._finish_job()

        self._threads.append(start_report(self, job.output_dir, None, lambda *a: None, done, failed,
                                          interpro=self.interpro_fn(), save_unmapped=self.save_unmapped_fn(),
                                          figures=self.figures_fn()))

    def _finish_job(self) -> None:
        job, self.current, self.run = self.current, None, None
        self.changed.emit()
        if job and job.batch and job.compare:
            self._maybe_compare(job.batch)
        self._next()

    def _maybe_compare(self, batch: str) -> None:
        jobs = [j for j in self.queue.jobs if j.batch == batch]
        if any(j.status in ("queued", "running", "reporting") for j in jobs):
            return
        done = [j for j in jobs if j.status == "done"]
        for j in jobs:
            self.queue.update(j, compare=False)  # compare each batch once
        if len(done) < 2:
            return
        from breseqy.report.compare import build_comparison
        out = Path(done[0].output_dir).parent / f"comparison_{_slug(batch)}"
        self.log.emit(f"Comparing {len(done)} samples of “{batch}”…")
        engine, ip = self.engine_fn(), self.interpro_fn()
        self._threads.append(run_in_thread(
            self, lambda p: build_comparison([j.output_dir for j in done], out, [j.name for j in done],
                                             interpro=ip, engine=engine),
            lambda res: self.compared.emit(str(res.html)),
            lambda tb: self.log.emit("Comparison failed:\n" + tb)))


def _slug(s: str) -> str:
    return "".join(c if c.isalnum() or c in "-_" else "_" for c in s).strip("_")


class QueueTab(QWidget):
    def __init__(self, main, parent=None):
        super().__init__(parent)
        self.main = main
        self.queue = JobQueue()
        self.runner = QueueRunner(self.queue, lambda: main.engine, main.interpro_settings,
                                  lambda: bool(main.run and main.run.is_running()), self)
        self.runner.changed.connect(self.refresh)
        self.runner.log.connect(main._append)
        self.runner.stage.connect(main._on_stage)
        self.runner.idle.connect(lambda: main.stage.setText("Queue finished."))
        self.runner.compared.connect(self._compared)
        self.runner.keep_awake_fn = lambda: main.keep_awake.isChecked()
        self.runner.save_unmapped_fn = lambda: main.save_unmapped.isChecked()
        self.runner.figures_fn = lambda: main.prefs.value("report_figures", True, type=bool)
        self.runner.report_done_fn = lambda res: main.prefs.setValue("last_report_run", str(Path(res.out_dir).parent))

        self.table = QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["Sample", "Status", "Batch", "Finished", "Results folder"])
        self.table.horizontalHeader().setSectionResizeMode(4, QHeaderView.Stretch)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.doubleClicked.connect(lambda _: self._open_report())

        def btn(text, fn, tip=""):
            b = QPushButton(text)
            b.clicked.connect(fn)
            b.setToolTip(tip)
            return b

        self.start_btn = btn("Start queue", self._start, "Run waiting samples one after another")
        self.pause_btn = btn("Pause after this sample", self.runner.pause,
                             "Let the sample that's running finish, then stop. Waiting samples stay in the "
                             "queue; press Start queue to continue")
        top = QHBoxLayout()
        for b in (btn("Add batch of samples…", self._add_batch, "Many samples, same reference and options"),
                  btn("Add the New run setup", self._add_current, "Queue what's filled in on the New run tab"),
                  self.start_btn, self.pause_btn,
                  btn("Cancel current", self.runner.cancel_current,
                      "Stop the sample that's running now and mark it Cancelled. The queue moves on to "
                      "the next waiting sample")):
            top.addWidget(b)
        top.addStretch()
        bottom = QHBoxLayout()
        for b in (btn("↑", lambda: self._move(-1), "Move the selected sample earlier in the queue"),
                  btn("↓", lambda: self._move(1), "Move the selected sample later in the queue"),
                  btn("Remove", self._remove, "Take the selected samples off the queue (results already "
                      "saved on disk are kept)"),
                  btn("Run again", self._retry, "Put the selected failed or cancelled samples back in the "
                      "queue to run again"),
                  btn("Open report", self._open_report, "Open the breseqy report of the selected finished "
                      "sample (double-clicking a row does the same)"),
                  btn("Compare selected…", self._compare_selected, "Build one comparison report for the "
                      "selected finished samples: shared mutations and genes hit more than once"),
                  btn("Clear finished", self._clear, "Remove finished samples from this list (their "
                      "results stay on disk)")):
            bottom.addWidget(b)
        bottom.addStretch()
        self.summary = QLabel()
        lay = QVBoxLayout(self)
        lay.addLayout(top)
        lay.addWidget(self.table, 1)
        lay.addLayout(bottom)
        lay.addWidget(self.summary)
        self.refresh()

    # ---- helpers
    def _selected(self) -> list[Job]:
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        return [self.queue.jobs[r] for r in rows if r < len(self.queue.jobs)]

    def refresh(self) -> None:
        jobs = self.queue.jobs
        self.table.setRowCount(len(jobs))
        for r, j in enumerate(jobs):
            vals = [j.name, STATUS_TEXT.get(j.status, j.status) + (f" — {j.message}" if j.message else ""),
                    j.batch, j.finished, j.output_dir]
            for c, v in enumerate(vals):
                it = QTableWidgetItem(v)
                if c == 1:
                    color = ({"done": "#5fd37f", "failed": "#ff7b72", "running": "#79b8ff", "reporting": "#79b8ff"}
                             if is_dark() else
                             {"done": "#1e8449", "failed": "#c0392b", "running": "#2e86c1", "reporting": "#2e86c1"})
                    if j.status in color:
                        it.setForeground(_qcolor(color[j.status]))
                self.table.setItem(r, c, it)
        self.table.resizeColumnsToContents()
        n = {s: sum(1 for j in jobs if j.status == s) for s in ("queued", "done", "failed")}
        state = "running" if self.runner.is_running() else ("will continue" if self.runner.active else "stopped")
        self.summary.setText(f"{len(jobs)} samples: {n['queued']} waiting, {n['done']} done, {n['failed']} failed · "
                             f"queue {state}.")
        self.start_btn.setEnabled(not self.runner.active and n["queued"] > 0)

    # ---- actions
    def _add_batch(self) -> None:
        if not self.main.fix_references():
            return
        tpl = self.main._config()
        start = str(Path(tpl.reads[0]).parent / "breseq_results") if tpl.reads else str(Path.home())
        d = BatchDialog(tpl, start, self)
        if d.exec() != QDialog.Accepted:
            return
        batch = d.batch.text().strip() or time.strftime("batch %Y-%m-%d %H%M")
        for name, cfg in d.configs():
            self.queue.add(cfg, name, batch, compare=d.compare.isChecked())
        self.refresh()
        if QMessageBox.question(self, "Start now?", f"{len(d.configs())} samples added. Start the queue now?") \
                == QMessageBox.Yes:
            self._start()

    def _add_current(self) -> None:
        if not self.main.fix_references():
            return
        cfg = self.main._config()
        problems = cfg.validate()
        if problems:
            QMessageBox.warning(self, "Can't add yet", "\n\n".join(problems))
            return
        self.queue.add(cfg, cfg.name)
        self.refresh()

    def _start(self) -> None:
        if self.main.engine is None:
            QMessageBox.information(self, "Not ready", "breseq is still being set up.")
            return
        waiting = [j for j in self.queue.jobs if j.status == "queued"]
        reads = list(dict.fromkeys(r for j in waiting for r in j.run_config.reads))
        mounts = list_mounts()
        places = sorted({d.describe() for r in reads if (d := drive_info(r, mounts)).risky})
        if places and QMessageBox.question(
                self, "Read files aren't on this Mac",
                f"Some read files are on {' and '.join(places)}. The queue reads them for hours; if the drive "
                "disconnects or sleeps, those samples fail.\n\nKeep it connected (and turn on ‘Keep this Mac "
                "awake’), or copy the reads to this Mac and add them again. Start the queue anyway?") != QMessageBox.Yes:
            return

        def reads_checked(bad):
            bad_paths = {b.path: b.message for b in bad}
            skipped = []
            for j in waiting:
                msgs = [bad_paths[str(Path(r))] for r in j.run_config.reads if str(Path(r)) in bad_paths]
                if msgs:
                    self.queue.update(j, status="failed", message="damaged read file; see the log",
                                      finished=time.strftime("%Y-%m-%d %H:%M"))
                    skipped.append(f"{j.name}: " + " ".join(msgs))
            self.refresh()
            if skipped:
                for line in skipped:
                    self.main._append("Not run: " + line)
                QMessageBox.warning(self, "Damaged read files",
                                    f"{len(skipped)} sample(s) have a damaged read file and were marked "
                                    "Failed instead of being run:\n\n" + "\n\n".join(skipped[:5]) +
                                    "\n\nThe other samples will run. Replace the files and use Run again.")
            if any(j.status == "queued" for j in self.queue.jobs):
                self.check_references([j for j in waiting if j.status == "queued"],
                                      lambda: self.main.check_domains(self._start_now))

        self.main.verify_read_files(reads, reads_checked)

    def check_references(self, jobs: list[Job], then) -> None:
        """For each sample, sample its reads against its reference (about a second each). Samples whose reads
        barely match are listed once: skip them (marked Failed), run them anyway, or cancel the start."""
        from breseqy.engine.refmatch import WARN_BELOW, check_samples, mapping_references
        main = self.main
        main.stage.setText("Checking that reads match the reference…")
        samples = [(j.id, j.run_config.reads, mapping_references(j.run_config)) for j in jobs]

        def prog(msg, i, n):
            main.progress.setRange(0, n)
            main.progress.setValue(i)
            main.stage.setText(msg + "…")

        def done(results):
            main.progress.setRange(0, 1)
            main.progress.setValue(0)
            main.stage.setText("Ready.")
            low = []
            for j in jobs:
                m = results.get(j.id)
                if m is None:
                    continue
                main._append(f"{j.name}: {m.summary()}")
                if m.suspicious:
                    low.append((j, m))
            if not low:
                then()
                return
            listing = "\n".join(f"• {j.name}: {m.fraction:.0%}" for j, m in low[:10]) + (
                f"\n• …and {len(low) - 10} more" if len(low) > 10 else "")
            box = QMessageBox(QMessageBox.Warning, "Is this the right reference?",
                              f"In {len(low)} sample{'s' if len(low) != 1 else ''}, less than {WARN_BELOW:.0%} of the "
                              f"DNA in the reads occurs in the reference (the right strain usually gives 95% or "
                              f"more):\n\n{listing}", parent=self)
            box.setInformativeText("These reads may not be from this strain or species, the reference may be missing "
                                   "part of the genome (such as a plasmid), or the sample may be contaminated. "
                                   "Skip these samples and run the rest?")
            skip = box.addButton("Skip These Samples", QMessageBox.AcceptRole)
            run = box.addButton("Run Them Anyway", QMessageBox.ActionRole)
            box.addButton(QMessageBox.Cancel)
            box.setDefaultButton(skip)
            box.exec()
            clicked = box.clickedButton()
            if clicked is skip:
                for j, m in low:
                    self.queue.update(j, status="failed", finished=time.strftime("%Y-%m-%d %H:%M"),
                                      message=f"reads don't match the reference ({m.fraction:.0%}); not run")
                    main._append(f"Not run: {j.name} (only {m.fraction:.0%} of its reads' DNA is in the reference).")
                self.refresh()
                if any(j.status == "queued" for j in self.queue.jobs):
                    then()
            elif clicked is run:
                main._append("Running anyway: " + ", ".join(j.name for j, _ in low))
                then()
            else:
                main._append("Queue not started.")

        def failed(tb):
            main._append("Reference check crashed (continuing): " + tb.strip().splitlines()[-1])
            then()

        self._refcheck_thread = run_in_thread(self, lambda p: check_samples(samples, p), done, failed, prog)

    def _start_now(self) -> None:
        self.runner.start()
        self.refresh()

    def _move(self, d: int) -> None:
        for j in self._selected()[:1]:
            self.queue.move(j.id, d)
            self.refresh()
            self.table.selectRow(self.queue.jobs.index(j))

    def _remove(self) -> None:
        for j in self._selected():
            self.queue.remove(j.id)
        self.refresh()

    def _retry(self) -> None:
        for j in self._selected():
            self.queue.requeue(j.id)
        self.refresh()

    def _clear(self) -> None:
        self.queue.clear_finished()
        self.refresh()

    def _open_report(self) -> None:
        for j in self._selected()[:1]:
            p = Path(j.report_html) if j.report_html else Path(j.output_dir) / "output" / "index.html"
            if p.exists():
                open_path(str(p))
            else:
                QMessageBox.information(self, "No results yet", f"{j.name} has no results yet.")

    def _compare_selected(self) -> None:
        done = [j for j in self._selected() if j.status == "done"]
        if len(done) < 2:
            QMessageBox.information(self, "Choose samples", "Select at least two finished samples to compare.")
            return
        self.main.compare_tab.set_runs([(j.name, j.output_dir) for j in done])
        self.main.tabs.setCurrentWidget(self.main.compare_tab)

    def _compared(self, html: str) -> None:
        self.main._append(f"Comparison ready: {html}")
        open_path(html)


def _qcolor(hexstr: str):
    from PySide6.QtGui import QColor
    return QColor(hexstr)
