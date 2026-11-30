"""Compare tab: pick finished breseq folders and build the comparison report."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QFileDialog, QFormLayout, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMessageBox, QPushButton,
    QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from breseqy.app.report_worker import run_in_thread
from breseqy.app.widgets import FolderPicker
from breseqy.report.reference import find_run_reference

REF_FILTER = "GenBank (*.gbk *.gb *.gbff *.genbank);;All files (*)"


class CompareTab(QWidget):
    def __init__(self, main, parent=None):
        super().__init__(parent)
        self.main = main
        intro = QLabel("Compare breseq results from several samples run against the <b>same reference</b>: "
                       "shared mutations, genes hit in more than one sample, and a sample × mutation table.")
        intro.setWordWrap(True)
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(["Sample name", "breseq results folder"])
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        add = QPushButton("Add results folders…")
        add.setToolTip("Choose finished breseq results folders (each one contains output/)")
        add.clicked.connect(self._add)
        rm = QPushButton("Remove")
        rm.setToolTip("Take the selected samples off this list (their results aren't deleted)")
        rm.clicked.connect(self._remove)
        row = QHBoxLayout()
        row.addWidget(add)
        row.addWidget(rm)
        row.addStretch()
        self.reference = QLineEdit()
        self.reference.setPlaceholderText("only needed if the folders have no data/reference.gff3")
        ref_btn = QPushButton("Choose…")
        ref_btn.clicked.connect(self._choose_ref)
        ref_row = QHBoxLayout()
        ref_row.addWidget(self.reference, 1)
        ref_row.addWidget(ref_btn)
        self.out = FolderPicker("Where to save the comparison")
        form = QFormLayout()
        form.addRow("Reference GenBank:", _wrap(ref_row))
        form.addRow("Save comparison in:", self.out)
        self.go = QPushButton("Compare samples")
        self.go.setToolTip("Build one report comparing the listed samples: mutations shared between them, "
                           "genes hit in more than one sample, and a sample × mutation table")
        self.go.setDefault(True)
        self.go.clicked.connect(self._compare)
        lay = QVBoxLayout(self)
        lay.addWidget(intro)
        lay.addLayout(row)
        lay.addWidget(self.table, 1)
        lay.addLayout(form)
        lay.addWidget(self.go)
        self._thread = None

    def set_runs(self, runs: list[tuple[str, str]]) -> None:
        self.table.setRowCount(0)
        for name, folder in runs:
            self._add_row(name, folder)
        if runs and not self.out.path():
            self.out.set_path(str(Path(runs[0][1]).parent / "comparison"))

    def _add_row(self, name: str, folder: str) -> None:
        r = self.table.rowCount()
        self.table.insertRow(r)
        self.table.setItem(r, 0, QTableWidgetItem(name))
        it = QTableWidgetItem(folder)
        it.setToolTip(folder)
        self.table.setItem(r, 1, it)

    def _add(self) -> None:
        d = QFileDialog.getExistingDirectory(self, "Choose a breseq results folder (contains output/)",
                                             self.out.path() or str(Path.home()))
        if not d:
            return
        root = Path(d).parent if Path(d).name == "output" else Path(d)
        if not (root / "output").is_dir():
            # maybe a folder of several runs: add each child that is a breseq run
            kids = [k for k in sorted(root.iterdir()) if (k / "output").is_dir()] if root.is_dir() else []
            if not kids:
                QMessageBox.warning(self, "Not a breseq folder", f"{d} has no breseq results (no output/ folder).")
                return
            for k in kids:
                self._add_row(k.name, str(k))
        else:
            self._add_row(root.name, str(root))
        if not self.out.path():
            self.out.set_path(str(root.parent / "comparison"))

    def _remove(self) -> None:
        for r in sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True):
            self.table.removeRow(r)

    def _choose_ref(self) -> None:
        f, _ = QFileDialog.getOpenFileName(self, "Reference GenBank", str(Path.home()), REF_FILTER)
        if f:
            self.reference.setText(f)

    def _compare(self) -> None:
        runs = [(self.table.item(r, 0).text().strip(), self.table.item(r, 1).text())
                for r in range(self.table.rowCount())]
        if len(runs) < 2:
            QMessageBox.information(self, "Add samples", "Add at least two breseq results folders.")
            return
        ref = self.reference.text().strip() or None
        if ref is None and any(find_run_reference(Path(f)) is None for _, f in runs):
            QMessageBox.warning(self, "Reference needed", "Some folders have no data/reference.gff3. "
                                "Choose the GenBank file used as the reference.")
            return
        out = self.out.path() or str(Path(runs[0][1]).parent / "comparison")
        from breseqy.report.compare import build_comparison
        self.go.setEnabled(False)
        self.main.progress.setRange(0, 0)
        self.main.stage.setText("Comparing samples…")
        engine, ip = self.main.engine, self.main.interpro_settings()

        def done(res):
            self.go.setEnabled(True)
            self.main.progress.setRange(0, 1)
            self.main.progress.setValue(1)
            for n in res.notes:
                self.main._append("Note: " + n)
            self.main.stage.setText(f"Comparison ready: {len(res.rows)} changes, {len(res.genes)} genes hit "
                                    "in more than one sample.")
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(res.html)))

        def failed(tb):
            self.go.setEnabled(True)
            self.main.progress.setRange(0, 1)
            self.main._append(tb)
            QMessageBox.warning(self, "Comparison failed", tb.strip().splitlines()[-1])

        self._thread = run_in_thread(
            self, lambda p: build_comparison([f for _, f in runs], out, [n for n, _ in runs], ref, ip, engine,
                                             progress=lambda m, i, n: p(m, i, n)),
            done, failed, lambda m, i, n: self.main.stage.setText(f"Comparing: {m}…"))


def _wrap(layout) -> QWidget:
    w = QWidget()
    layout.setContentsMargins(0, 0, 0, 0)
    w.setLayout(layout)
    return w
