"""New genome tab: build a GenBank file of the sequenced strain from a finished run (engine/newgenome.py)."""
from __future__ import annotations

import warnings
from pathlib import Path

from PySide6.QtCore import Qt, QUrl
from PySide6.QtGui import QColor, QDesktopServices
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QFileDialog, QGroupBox, QHBoxLayout, QHeaderView, QLabel, QMessageBox, QPushButton,
    QScrollArea, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from breseqy.app.report_worker import run_in_thread
from breseqy.app.widgets import FileList, FolderPicker, help_style, is_dark
from breseqy.engine.newgenome import (
    CHECK_COVERAGE, ExtraSeq, Plan, build, check_config, check_result, collect, default_output, placed_changes,
    placement_config,
)
from breseqy.engine.runner import BreseqRun

DNA_FILTER = "DNA (*.fasta *.fa *.fna *.gbk *.gb *.gbff *.genbank);;All files (*)"
SOURCE_TEXT = {"breseq": "breseq", "inferred": "breseqy (from junctions)", "contig": "contig placed by breseqy"}


def _item(text: str, tip: str = "") -> QTableWidgetItem:
    it = QTableWidgetItem(text)
    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
    if tip:
        it.setToolTip(tip)
    return it


class NewGenomeTab(QWidget):
    def __init__(self, main, parent=None):
        super().__init__(parent)
        self.main = main
        self.plan: Plan | None = None
        self.built: Path | None = None
        self.run: BreseqRun | None = None
        self._threads = []

        intro = QLabel("Make a GenBank file of the strain you sequenced: the reference with every mutation breseq "
                       "found put in, so a new run against it comes back clean. Polymorphisms are never applied. "
                       "Everything breseqy adds or changes beyond small changes carries a <b>/note</b> starting "
                       "“breseqy:”.")
        intro.setWordWrap(True)

        # 1. report
        self.folder = FolderPicker("Choose a breseq results folder (the one containing output/)")
        self.folder.setToolTip("The finished run whose mutations go into the new genome. Starts with the last "
                               "report breseqy made.")
        load = QPushButton("Load")
        load.setToolTip("Read the run's mutations and the junctions breseqy can interpret")
        load.clicked.connect(self.load)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(["Change", "Where", "Found by", "Note"])
        h = self.table.horizontalHeader()
        h.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        h.setSectionResizeMode(3, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setMinimumHeight(190)
        self.table.itemChanged.connect(self._ticked)
        self.homopolymer = QCheckBox("Include changes in homopolymer runs (possible sequencing errors)")
        self.homopolymer.setToolTip("Insertions or deletions that change the length of a run like AAAAAAA are a "
                                    "common sequencing error. breseq called these in all reads, but they're left "
                                    "out unless you tick this.")
        self.homopolymer.toggled.connect(self._homopolymer)
        g1 = self._group("1. Mutation report", [self._row(self.folder, load), self.info, self.table, self.homopolymer])

        # 2. extra DNA
        self.extras = QTableWidget(0, 4)
        self.extras.setHorizontalHeaderLabels(["Extra DNA", "Length", "From", "Put it in as"])
        self.extras.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.extras.verticalHeader().setVisible(False)
        self.extras.setMinimumHeight(110)
        self.extras.itemChanged.connect(self._extra_ticked)
        add = QPushButton("Add DNA File…")
        add.setToolTip("Add a plasmid or other sequence (FASTA or GenBank; a GenBank file keeps its annotation)")
        add.clicked.connect(self._add_dna)
        self.place_btn = QPushButton("Find Where They Go")
        self.place_btn.setToolTip("Run breseq again with these sequences as junction-only references, to find where "
                                  "they join the genome (takes about as long as a run)")
        self.place_btn.clicked.connect(self._place)
        self.reads = FileList("Reads", "Reads (*.fastq *.fq *.fastq.gz *.fq.gz);;All files (*)",
                              "The run's read files (needed to place DNA and to check the new genome)", rows=2)
        self.refprob = QLabel("")
        self.refprob.setWordWrap(True)
        self.fix_ref = QCheckBox("Fix these reference problems in the new genome")
        self.fix_ref.setChecked(True)
        self.fix_ref.setToolTip("Apply breseqy's GenBank fixes (duplicate locus tags, stray source feature, odd-length "
                                "CDS, broken qualifiers) before putting the mutations in. Coordinates don't change.")
        g2 = self._group("2. Extra DNA and reference check",
                         [self._hint("Sequences that aren't in the reference: contigs pieced together from reads that "
                                     "didn't match it, and anything you add. Unplaced ones go in as separate "
                                     "sequences with a note."),
                          self.extras, self._row(add, self.place_btn), self.reads, self.refprob, self.fix_ref])

        # 3. build
        self.build_btn = QPushButton("Build and Save…")
        self.build_btn.setToolTip("Apply the ticked changes and save the new GenBank file")
        self.build_btn.clicked.connect(self._build)
        self.show_btn = QPushButton("Show in Finder")
        self.show_btn.clicked.connect(lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.built.parent))))
        self.show_btn.setEnabled(False)
        self.result = QLabel("")
        self.result.setWordWrap(True)
        self.result.setTextInteractionFlags(Qt.TextSelectableByMouse)
        g3 = self._group("3. Build the new genome", [self._row(self.build_btn, self.show_btn), self.result])

        # 4. check
        self.all_reads = QCheckBox(f"Use all reads (slower; otherwise coverage is limited to {CHECK_COVERAGE}×)")
        self.all_reads.setToolTip("Also used when finding where extra DNA goes")
        self.check_btn = QPushButton("Run breseq on the New Genome")
        self.check_btn.setToolTip("Map the same reads to the new genome; a perfect genome gives no mutations and no "
                                  "new junctions")
        self.check_btn.clicked.connect(self._check)
        self.check_btn.setEnabled(False)
        self.again_btn = QPushButton("Apply What's Left")
        self.again_btn.setToolTip("Load what the check run still found, to add it and build again")
        self.again_btn.clicked.connect(self._again)
        self.again_btn.setEnabled(False)
        self.check_info = QLabel("")
        self.check_info.setWordWrap(True)
        g4 = self._group("4. Check it", [self.all_reads, self._row(self.check_btn, self.again_btn), self.check_info])

        body = QWidget()
        lay = QVBoxLayout(body)
        for w in (intro, g1, g2, g3, g4):
            lay.addWidget(w)
        lay.addStretch()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(body)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addWidget(scroll)
        self._set_enabled()

    # ---------------------------------------------------------------- layout helpers
    @staticmethod
    def _group(title, widgets) -> QGroupBox:
        g = QGroupBox(title)
        v = QVBoxLayout(g)
        for w in widgets:
            v.addWidget(w) if isinstance(w, QWidget) else v.addLayout(w)
        return g

    @staticmethod
    def _row(*widgets) -> QHBoxLayout:
        r = QHBoxLayout()
        for w in widgets:
            r.addWidget(w, 1 if isinstance(w, FolderPicker) else 0)
        r.addStretch()
        return r

    @staticmethod
    def _hint(text) -> QLabel:
        lab = QLabel(text)
        lab.setWordWrap(True)
        lab.setStyleSheet(help_style())
        return lab

    def showEvent(self, ev) -> None:
        if not self.folder.path():
            last = self.main.prefs.value("last_report_run", "")
            if last and Path(last).is_dir():
                self.folder.set_path(last)
        super().showEvent(ev)

    # ------------------------------------------------------------------------ load
    def load(self) -> None:
        d = self.folder.path()
        if not d or not Path(d).is_dir():
            QMessageBox.information(self, "Choose a run", "Choose a finished breseq results folder first.")
            return
        self.info.setText("Reading the run…")
        self._busy(True)

        def done(plan):
            self._busy(False)
            self.use_plan(plan)

        def failed(tb):
            self._busy(False)
            self.info.setText("")
            QMessageBox.warning(self, "Couldn't read this run", tb.strip().splitlines()[-1])

        self._threads.append(run_in_thread(self, lambda p: collect(d), done, failed))

    def use_plan(self, plan: Plan) -> None:
        self.plan = plan
        self.built = None
        for c in plan.changes:
            if c.homopolymer and c.applicable:
                c.enabled = self.homopolymer.isChecked()
        n_app = sum(1 for c in plan.changes if c.applicable)
        self.info.setText(f"<b>{plan.sample}</b> against {', '.join(r.name for r in plan.references)}: "
                          f"{n_app} change(s) can be applied, {len(plan.changes) - n_app} can't. "
                          + " ".join(plan.notes))
        self.reads.list.clear()
        self.reads._refresh_placeholder()
        self.reads.add_paths([r for r in plan.reads if Path(r).exists()])
        probs = plan.reference_problems
        self.refprob.setText(("Reference problems found: " + " • ".join(p[:140] for p in probs[:4])
                              + (" …" if len(probs) > 4 else "")) if probs else "The reference has no problems breseqy knows of.")
        self.fix_ref.setVisible(bool(probs))
        self._fill()
        self.result.setText("")
        self.check_info.setText("")
        self._set_enabled()

    def _fill(self) -> None:
        self.table.blockSignals(True)
        self.table.setRowCount(0)
        grey = QColor("#8a8f98" if is_dark() else "#9a9a9a")
        for c in self.plan.changes:
            r = self.table.rowCount()
            self.table.insertRow(r)
            name = _item(c.label, c.why_not)
            if c.applicable:
                name.setFlags(name.flags() | Qt.ItemIsUserCheckable)
                name.setCheckState(Qt.Checked if c.enabled else Qt.Unchecked)
            name.setData(Qt.UserRole, c.key)
            note = c.why_not or ("gets a /note" if c.major else "")
            row = [name, _item(c.where), _item(SOURCE_TEXT.get(c.source, c.source)), _item(note)]
            for i, it in enumerate(row):
                if not c.applicable:
                    it.setForeground(grey)
                self.table.setItem(r, i, it)
        self.table.blockSignals(False)
        self._fill_extras()

    def _fill_extras(self) -> None:
        self.extras.blockSignals(True)
        self.extras.setRowCount(0)
        for i, x in enumerate(self.plan.extras if self.plan else []):
            r = self.extras.rowCount()
            self.extras.insertRow(r)
            name = _item(x.name, x.note)
            name.setFlags(name.flags() | Qt.ItemIsUserCheckable)
            name.setCheckState(Qt.Checked if x.enabled else Qt.Unchecked)
            name.setData(Qt.UserRole, i)
            self.extras.setItem(r, 0, name)
            self.extras.setItem(r, 1, _item(f"{len(x.seq):,} bp"))
            self.extras.setItem(r, 2, _item("unmatched reads" if x.source == "contig" else "your file"))
            how = QComboBox()
            how.addItems(["Separate sequence (find where it goes first)", "Separate sequence only"])
            how.setCurrentIndex(0 if x.place else 1)
            how.setToolTip("Find Where They Go looks only for sequences set to be placed")
            how.currentIndexChanged.connect(lambda k, x=x: setattr(x, "place", k == 0))
            self.extras.setCellWidget(r, 3, how)
        self.extras.blockSignals(False)

    def _ticked(self, it: QTableWidgetItem) -> None:
        key = it.data(Qt.UserRole)
        c = next((c for c in self.plan.changes if c.key == key), None) if self.plan else None
        if c is not None:
            c.enabled = it.checkState() == Qt.Checked

    def _extra_ticked(self, it: QTableWidgetItem) -> None:
        i = it.data(Qt.UserRole)
        if self.plan and i is not None and it.column() == 0:
            self.plan.extras[i].enabled = it.checkState() == Qt.Checked

    def _homopolymer(self, on: bool) -> None:
        if not self.plan:
            return
        for c in self.plan.changes:
            if c.homopolymer and c.applicable:
                c.enabled = on
        self._fill()

    # ------------------------------------------------------------------- extra DNA
    def _add_dna(self) -> None:
        if not self.plan:
            return
        files, _ = QFileDialog.getOpenFileNames(self, "Add DNA (FASTA or GenBank)", str(self.plan.run_dir), DNA_FILTER)
        for f in files:
            try:
                self.plan.extras += _read_dna(Path(f))
            except (OSError, ValueError) as exc:
                QMessageBox.warning(self, "Couldn't read that file", f"{Path(f).name}: {exc}")
        self._fill_extras()

    def _place(self) -> None:
        if not self._ready_to_run():
            return
        if not any(x.enabled and x.place for x in self.plan.extras):
            QMessageBox.information(self, "Nothing to place", "There's no extra DNA set to be placed.")
            return
        self.plan.reads = self.reads.paths()
        cfg = placement_config(self.plan, self.all_reads.isChecked())
        self._start_run(cfg, "Finding where the extra DNA joins the genome", self._placed)

    def _placed(self, ok: bool) -> None:
        if not ok:
            return
        try:
            found = placed_changes(self.plan, self.plan.work / "placement")
        except Exception as exc:          # a finished run we can't read shouldn't lose the plan
            QMessageBox.warning(self, "Couldn't read the placement run", str(exc))
            return
        self.plan.changes = [c for c in self.plan.changes if not c.key.startswith("placed:")] + found
        self._fill()
        names = ", ".join(c.inserted.name for c in found if c.inserted)
        left = [x for x in self.plan.extras if x.enabled]
        self._fill_extras()
        detail = "\n\n".join(f"{x.name}: " + (x.note.split("Junctions found: ")[1] if "Junctions found: " in x.note
                                               else "no junctions to the genome found") for x in left)
        self.main._append(f"Placed in the genome: {names or 'nothing'}. " + detail.replace("\n\n", " | "))
        QMessageBox.information(self, "Extra DNA", (f"Placed in the genome: {names}." if names else
                                "Nothing could be placed: breseq needs a junction at both ends of a sequence.")
                                + (f"\n\nThese go in as separate sequences, with a note of what was found:\n\n{detail}"
                                   if left else ""))

    # ------------------------------------------------------------------------ build
    def _build(self) -> None:
        if not self.plan or self.main.engine is None:
            return
        start = str(self.built.with_name(self.built.stem + "_v2.gbk")) if self.built else str(default_output(self.plan))
        Path(start).parent.mkdir(parents=True, exist_ok=True)
        out, _ = QFileDialog.getSaveFileName(self, "Save the new genome", start, "GenBank (*.gbk)")
        if not out:
            return
        self.result.setText("Building…")
        self._busy(True)
        plan, engine, fix = self.plan, self.main.engine, self.fix_ref.isChecked()

        def done(res):
            self._busy(False)
            self.built = res.path
            lines = [f"Saved <b>{res.path.name}</b> with {len(res.applied)} change(s)."]
            for sid, (old, new) in res.lengths.items():
                lines.append(f"{sid}: {old:,} → {new:,} bp" if old else f"{sid}: {new:,} bp (added)")
            if res.disrupted:
                lines.append(f"Genes now /pseudo: {', '.join(res.disrupted[:12])}" + (" …" if len(res.disrupted) > 12 else ""))
            lines.append(f"{res.added_features} feature(s) added, {res.removed_features} removed with deleted DNA. "
                         f"A table of changes and their new positions is saved next to it "
                         f"({res.path.with_suffix('.changes.tsv').name}).")
            lines += [f"• {n}" for n in res.notes[:6]]
            self.result.setText("<br>".join(lines))
            self.main._append(f"New genome saved: {res.path}")
            self._set_enabled()

        def failed(tb):
            self._busy(False)
            self.result.setText("")
            QMessageBox.warning(self, "Couldn't build the new genome", tb.strip().splitlines()[-1])

        self._threads.append(run_in_thread(self, lambda p: build(plan, out, engine, fix_reference=fix), done, failed))

    # ------------------------------------------------------------------------ check
    def _check(self) -> None:
        if not self.built or not self._ready_to_run():
            return
        self.plan.reads = self.reads.paths()
        cfg = check_config(self.plan, self.built, self.all_reads.isChecked())
        self._start_run(cfg, "Checking the new genome", self._checked)

    def _checked(self, ok: bool) -> None:
        if not ok:
            return
        try:
            r = check_result(self.plan.work / "check")
        except OSError as exc:
            QMessageBox.warning(self, "Couldn't read the check run", str(exc))
            return
        detail = ""
        if not r.clean:
            detail = "<br>Still found: " + ", ".join((r.mutations + r.junctions)[:8])
        self.check_info.setText(("✅ " if r.clean else "") + r.summary() + detail)
        self.main._append("Check of the new genome: " + r.summary())
        self.again_btn.setEnabled(not r.clean)

    def _again(self) -> None:
        check = self.plan.work / "check"
        prev = self.built
        self.info.setText("Reading what the check run found…")
        self._busy(True)

        def done(plan):
            self._busy(False)
            self.use_plan(plan)
            self.built = prev                     # so the next save suggests NAME_v2.gbk
            self.info.setText(self.info.text() + " These are the changes still needed on top of the new genome; "
                              "build again to add them.")

        def failed(tb):
            self._busy(False)
            QMessageBox.warning(self, "Couldn't read the check run", tb.strip().splitlines()[-1])

        self._threads.append(run_in_thread(self, lambda p: collect(check, [prev]), done, failed))

    # ------------------------------------------------------------------ breseq runs
    def _ready_to_run(self) -> bool:
        if not self.plan or self.main.engine is None:
            return False
        if (self.main.run and self.main.run.is_running()) or self.main.queue_tab.runner.is_running() \
                or (self.run and self.run.is_running()):
            QMessageBox.information(self, "breseq is busy", "Wait for the current breseq run or the queue to finish.")
            return False
        if not self.reads.paths():
            QMessageBox.information(self, "Reads needed", "Add the run's read files (step 2) first.")
            return False
        return True

    def _start_run(self, cfg, what: str, then) -> None:
        main = self.main
        main._append(f"=== New genome: {what} ===")
        self.run = BreseqRun(main.engine, cfg, self)
        self.run.keep_awake = main.keep_awake.isChecked()
        self.run.output.connect(main._append)
        self.run.stage_changed.connect(lambda n, i, t: (main.stage.setText(f"{what}: {n}"),
                                                         main.progress.setRange(0, t), main.progress.setValue(i)))
        self.run.finished.connect(lambda code, status: self._run_done(status, what, then))
        self._busy(True)
        main.stage.setText(f"{what}…")
        main.progress.setRange(0, 0)
        self.run.start()

    def _run_done(self, status: str, what: str, then) -> None:
        main = self.main
        self._busy(False)
        main.progress.setRange(0, 1)
        main.progress.setValue(1 if status == "ok" else 0)
        if status == "ok":
            main.stage.setText(f"{what}: done.")
        elif status == "failed" and self.run and self.run.explanation:
            main._explain_failure(self.run.explanation)
        else:
            main.stage.setText(f"{what}: {status}.")
        then(status == "ok")

    # -------------------------------------------------------------------- states
    def _busy(self, on: bool) -> None:
        self._is_busy = on
        self._set_enabled()

    def _set_enabled(self) -> None:
        busy = getattr(self, "_is_busy", False)
        have = self.plan is not None
        self.build_btn.setEnabled(have and not busy)
        self.place_btn.setEnabled(have and not busy)
        self.check_btn.setEnabled(bool(self.built) and not busy)
        self.show_btn.setEnabled(bool(self.built))


def _read_dna(path: Path) -> list[ExtraSeq]:
    """Sequences from a FASTA or GenBank file (GenBank keeps its features and circular topology)."""
    from Bio import SeqIO
    with open(path, encoding="utf-8", errors="replace") as fh:
        head = fh.read(200).lstrip()
    fmt = "genbank" if head.startswith("LOCUS") else "fasta"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        recs = list(SeqIO.parse(str(path), fmt))
    if not recs:
        raise ValueError("no sequences found")
    return [ExtraSeq(r.name if fmt == "genbank" else r.id, str(r.seq).upper(), "added", f"added from {path.name}",
                     features=list(r.features) if fmt == "genbank" else [],
                     circular=r.annotations.get("topology") == "circular") for r in recs]
